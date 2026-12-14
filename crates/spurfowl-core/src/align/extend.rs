//! Two-stage DNA linear extension:
//! 1. Fast ungapped extension for clean/low-mismatch WES reads (zero DP overhead).
//! 2. SIMD-friendly `i16` stack-banded Gotoh affine-gap DP (`const HAS_N: bool` specialization +
//!    self-padded Kogge-Stone `g1/g2/g4/g8` horizontal `E` prefix-max, zero per-call heap
//!    allocations) with clean CIGAR traceback (no leading `D`/`I` after `S`).
//! 3. Paired `R1 ∩ R2` target intersection prioritization before extension.
//! 4. **Concordant** whole-genome competitive decoy pairing (`decoy_id_1 == decoy_id_2`, FR
//!    within `max_insert_size`) + calibrated MAPQ (`AS1` vs `AS2`).
//! 5. Strict FR inward orientation check (rejects RF outie pairs) & cross-target mate rescue.

use crate::align::seed::{
    boost_paired_decoy_intersection, boost_paired_target_intersection, collect_decoy_seeds,
    collect_target_seeds, SeedCandidate, SeedScratch,
};
use crate::align::{
    compute_mapq, AlignConfig, CigarOp, PairedAlignOutcome, ReadAlignment, SingleAlignOutcome,
};
use crate::index::MmapIndex;
use crate::seq::{append_normalized, append_revcomp_normalized};
use smallvec::SmallVec;

const NEG_INF_I16: i16 = -24_000;
const NEG_INF_I32: i32 = -1_000_000_000;
const KS_BAND: usize = 24;
const KS_WIDTH: usize = 2 * KS_BAND + 1; // 49
const KS_PAD: usize = 32; // self-padding for branchless Kogge-Stone shifts 1..32
const KS_FAST_BAND: usize = 8;
const KS_FAST_WIDTH: usize = 2 * KS_FAST_BAND + 1; // 17
const KS_FAST_PAD: usize = 16; // self-padding for branchless Kogge-Stone shifts 1..16

/// Reusable per-thread scratch space for alignment (zero per-read heap allocations).
pub struct AlignScratch {
    pub seed_r1: SeedScratch,
    pub seed_r2: SeedScratch,
    pub r1_fwd: Vec<u8>,
    pub r1_rc: Vec<u8>,
    pub r2_fwd: Vec<u8>,
    pub r2_rc: Vec<u8>,
    pub ref_buf: Vec<u8>,
    pub dp_h: Vec<i32>,
    pub dp_prev_h: Vec<i32>,
    pub dp_f: Vec<i32>,
    pub dp_prev_f: Vec<i32>,
    pub dp_tb: Vec<u8>,
}

impl AlignScratch {
    pub fn new() -> Self {
        Self {
            seed_r1: SeedScratch::default(),
            seed_r2: SeedScratch::default(),
            r1_fwd: Vec::with_capacity(256),
            r1_rc: Vec::with_capacity(256),
            r2_fwd: Vec::with_capacity(256),
            r2_rc: Vec::with_capacity(256),
            ref_buf: Vec::with_capacity(512),
            dp_h: Vec::with_capacity(128),
            dp_prev_h: Vec::with_capacity(128),
            dp_f: Vec::with_capacity(128),
            dp_prev_f: Vec::with_capacity(128),
            dp_tb: Vec::with_capacity(256 * 64),
        }
    }
}

impl Default for AlignScratch {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Clone, Debug)]
struct LinearHit {
    score: i32,
    ref_start: usize,
    ref_len: usize,
    mismatches: u16,
    indels: u16,
    left_clip: u16,
    right_clip: u16,
    cigar: SmallVec<[CigarOp; 8]>,
}

#[derive(Copy, Clone, Debug)]
struct DecoyScoredHit {
    decoy_id: u32,
    local_start: u32,
    ref_len: u32,
    is_rc: bool,
    score: i32,
}

/// Optimal O(L) local ungapped extension along `q_in_r` (with exact `clip_penalty` for clipped
/// ends): uses a fast exact-equality / <=2-mismatch single-pass prefilter before Kadane scan.
fn extend_ungapped(q: &[u8], r: &[u8], q_in_r: i32, cfg: &AlignConfig) -> Option<LinearHit> {
    let qlen = q.len() as i32;
    let rlen = r.len() as i32;
    let q_start = (-q_in_r).max(0) as usize;
    let r_start = q_in_r.max(0) as usize;
    let max_ov = (qlen - q_start as i32).min(rlen - r_start as i32);
    if max_ov <= 0 {
        return None;
    }
    let ov = max_ov as usize;

    // Fast path for full-length contained reads (~70-85% of clean WES reads):
    // 1) Exact match via SIMD memcmp (`q == r_aln`) when no 'N' bases are present.
    // 2) Single-pass mismatch count when `mm <= 2` and clipping provably cannot beat full-length.
    if q_start == 0 && ov == q.len() && cfg.match_score > 0 && cfg.mismatch_penalty >= cfg.clip_penalty {
        let r_aln = &r[r_start..r_start + ov];
        if q == r_aln && !q.contains(&b'N') {
            let mut cigar = SmallVec::new();
            cigar.push(CigarOp::Match(ov as u16));
            return Some(LinearHit {
                score: (ov as i32) * cfg.match_score,
                ref_start: r_start,
                ref_len: ov,
                mismatches: 0,
                indels: 0,
                left_clip: 0,
                right_clip: 0,
                cigar,
            });
        }
        let mut mm = 0u16;
        let mut has_n = false;
        let mut first_mm = usize::MAX;
        let mut last_mm = 0usize;
        for (i, (&qb, &rb)) in q.iter().zip(r_aln.iter()).enumerate() {
            if qb != rb {
                if qb == b'N' || rb == b'N' {
                    has_n = true;
                    break;
                }
                mm += 1;
                if first_mm == usize::MAX {
                    first_mm = i;
                }
                last_mm = i;
                if mm > 2 {
                    break;
                }
            } else if qb == b'N' {
                has_n = true;
                break;
            }
        }
        if !has_n
            && (mm <= 1
                || (mm == 2 && first_mm >= 3 && last_mm + 3 < ov && last_mm - first_mm >= 4))
        {
            let score = ((ov - mm as usize) as i32) * cfg.match_score + (mm as i32) * cfg.mismatch_penalty;
            if score > 0 {
                let mut cigar = SmallVec::new();
                cigar.push(CigarOp::Match(ov as u16));
                return Some(LinearHit {
                    score,
                    ref_start: r_start,
                    ref_len: ov,
                    mismatches: mm,
                    indels: 0,
                    left_clip: 0,
                    right_clip: 0,
                    cigar,
                });
            }
        }
    }

    // Kadane-style local ungapped scan matching banded Gotoh's clip_penalty semantics
    let mut best_score = i32::MIN;
    let mut best_s = 0usize;
    let mut best_e = 0usize;
    let mut cur_score = 0i32;
    let mut cur_s = 0usize;

    for i in 0..ov {
        let qb = q[q_start + i];
        let rb = r[r_start + i];
        let sub = if qb == b'N' || rb == b'N' {
            cfg.ambig_score
        } else if qb == rb {
            cfg.match_score
        } else {
            cfg.mismatch_penalty
        };
        let restart_pen = if q_start + i > 0 { cfg.clip_penalty } else { 0 };
        let start_here = restart_pen + sub;
        if i == 0 || start_here > cur_score + sub {
            cur_score = start_here;
            cur_s = i;
        } else {
            cur_score += sub;
        }
        let end_pen = if q_start + i + 1 < q.len() {
            cfg.clip_penalty
        } else {
            0
        };
        let total = cur_score + end_pen;
        if total > best_score {
            best_score = total;
            best_s = cur_s;
            best_e = i + 1;
        }
    }
    if best_e <= best_s || best_score <= 0 {
        return None;
    }

    let aln_len = best_e - best_s;
    let mut mismatches = 0u16;
    for i in best_s..best_e {
        let qb = q[q_start + i];
        let rb = r[r_start + i];
        if qb != b'N' && rb != b'N' && qb != rb {
            mismatches += 1;
        }
    }
    let left_clip = (q_start + best_s) as u16;
    let right_clip = (q.len() - (q_start + best_e)) as u16;
    let mut cigar = SmallVec::new();
    if left_clip > 0 {
        cigar.push(CigarOp::SoftClip(left_clip));
    }
    cigar.push(CigarOp::Match(aln_len as u16));
    if right_clip > 0 {
        cigar.push(CigarOp::SoftClip(right_clip));
    }
    Some(LinearHit {
        score: best_score,
        ref_start: r_start + best_s,
        ref_len: aln_len,
        mismatches,
        indels: 0,
        left_clip,
        right_clip,
        cigar,
    })
}

/// Returns `true` if a clipped tail is clearly non-genomic adapter read-through, NovaSeq poly-G/poly-C,
/// or long enough (`>= 26 bp = k + w - 1`) that a genuine indel would have triggered a shifted minimizer.
#[inline]
fn is_non_indel_clip_tail(tail: &[u8]) -> bool {
    let n = tail.len();
    if n == 0 {
        return true;
    }
    if n >= 26 {
        return true;
    }
    let g_cnt = tail.iter().filter(|&&b| b == b'G').count();
    let c_cnt = tail.iter().filter(|&&b| b == b'C').count();
    if n >= 6 && (g_cnt * 4 >= n * 3 || c_cnt * 4 >= n * 3) {
        return true;
    }
    if n >= 8
        && (memchr::memmem::find(tail, b"AGATCGGA").is_some()
            || memchr::memmem::find(tail, b"TCCGATCT").is_some()
            || memchr::memmem::find(tail, b"CTGTCTCT").is_some()
            || memchr::memmem::find(tail, b"AGAGACAG").is_some())
    {
        return true;
    }
    false
}

/// Dispatch banded Gotoh DP: uses SIMD-friendly `i16` stack-banded Kogge-Stone DP with
/// narrow fast-tier (`±8 bp`, 17 cells) when `!need_wide_band`, wide tier (`±24 bp`, 49 cells)
/// when `need_wide_band`, and `score_only` zero-traceback mode for competitive decoys!
#[allow(clippy::too_many_arguments)]
fn extend_banded_gotoh(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    need_wide_band: bool,
    score_only: bool,
    min_score: i32,
    cfg: &AlignConfig,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<LinearHit> {
    if q.is_empty() || r.is_empty() {
        return None;
    }
    let fits_ks_i16 = cfg.band_width == KS_BAND
        && q.len() <= 512
        && r.len() <= 1024
        && cfg.match_score >= 0
        && cfg.mismatch_penalty <= 0
        && cfg.gap_open <= 0
        && cfg.gap_open >= -1000
        && cfg.gap_extend <= 0
        && cfg.gap_extend >= -1000
        && cfg.gap_extend >= cfg.gap_open
        && cfg.clip_penalty >= -1000
        && cfg.ambig_score.abs() <= 1000
        && ((q.len() + r.len()) as i32) * cfg.match_score.max(-cfg.mismatch_penalty) <= 10_000;

    if fits_ks_i16 {
        let has_n = q.contains(&b'N') || r.contains(&b'N');
        match (need_wide_band, score_only, has_n) {
            (false, false, false) => extend_banded_gotoh_i16_ks::<false, false, KS_FAST_BAND, KS_FAST_WIDTH, KS_FAST_PAD, { KS_FAST_PAD + KS_FAST_WIDTH }>(q, r, diag_offset, min_score, cfg, dp_tb),
            (false, false, true) => extend_banded_gotoh_i16_ks::<true, false, KS_FAST_BAND, KS_FAST_WIDTH, KS_FAST_PAD, { KS_FAST_PAD + KS_FAST_WIDTH }>(q, r, diag_offset, min_score, cfg, dp_tb),
            (false, true, false) => extend_banded_gotoh_i16_ks::<false, true, KS_FAST_BAND, KS_FAST_WIDTH, KS_FAST_PAD, { KS_FAST_PAD + KS_FAST_WIDTH }>(q, r, diag_offset, min_score, cfg, dp_tb),
            (false, true, true) => extend_banded_gotoh_i16_ks::<true, true, KS_FAST_BAND, KS_FAST_WIDTH, KS_FAST_PAD, { KS_FAST_PAD + KS_FAST_WIDTH }>(q, r, diag_offset, min_score, cfg, dp_tb),
            (true, false, false) => extend_banded_gotoh_i16_ks::<false, false, KS_BAND, KS_WIDTH, KS_PAD, { KS_PAD + KS_WIDTH }>(q, r, diag_offset, min_score, cfg, dp_tb),
            (true, false, true) => extend_banded_gotoh_i16_ks::<true, false, KS_BAND, KS_WIDTH, KS_PAD, { KS_PAD + KS_WIDTH }>(q, r, diag_offset, min_score, cfg, dp_tb),
            (true, true, false) => extend_banded_gotoh_i16_ks::<false, true, KS_BAND, KS_WIDTH, KS_PAD, { KS_PAD + KS_WIDTH }>(q, r, diag_offset, min_score, cfg, dp_tb),
            (true, true, true) => extend_banded_gotoh_i16_ks::<true, true, KS_BAND, KS_WIDTH, KS_PAD, { KS_PAD + KS_WIDTH }>(q, r, diag_offset, min_score, cfg, dp_tb),
        }
    } else {
        extend_banded_gotoh_i32(q, r, diag_offset, min_score, cfg, dp_h, dp_prev_h, dp_f, dp_prev_f, dp_tb)
    }
}

/// SIMD-friendly `i16` stack-banded Gotoh affine-gap semi-global/local DP with:
/// - `const HAS_N: bool`, `const SCORE_ONLY: bool`, and const `(BAND, WIDTH, PAD, BUF)` specialization
/// - Branchless contiguous `b_lo..b_hi` inner slice loops (auto-vectorizable to NEON/AVX2 `i16`)
/// - Self-padded Kogge-Stone horizontal `E` prefix-max (zero heap allocations in DP loop).
fn extend_banded_gotoh_i16_ks<
    const HAS_N: bool,
    const SCORE_ONLY: bool,
    const BAND: usize,
    const WIDTH: usize,
    const PAD: usize,
    const BUF: usize,
>(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    min_score: i32,
    cfg: &AlignConfig,
    dp_tb: &mut Vec<u8>,
) -> Option<LinearHit> {
    let qlen = q.len();
    let rlen = r.len();
    let match_sc = cfg.match_score as i16;
    let mm_pen = cfg.mismatch_penalty as i16;
    let ambig_sc = cfg.ambig_score as i16;
    let gap_oe = (cfg.gap_open + cfg.gap_extend) as i16;
    let gap_e = cfg.gap_extend as i16;
    let clip_pen = cfg.clip_penalty as i16;

    let g1 = gap_e;
    let g2 = gap_e.saturating_mul(2);
    let g4 = gap_e.saturating_mul(4);
    let g8 = gap_e.saturating_mul(8);
    let g16 = gap_e.saturating_mul(16);
    let g32 = gap_e.saturating_mul(32);

    if !SCORE_ONLY {
        let need_tb = (qlen + 1) * WIDTH;
        if dp_tb.len() < need_tb {
            dp_tb.resize(need_tb, 0u8);
        }
    }

    let mut h_prev = [NEG_INF_I16; WIDTH];
    let mut f_prev = [NEG_INF_I16; WIDTH];
    let mut h_cur = [NEG_INF_I16; WIDTH];
    let mut f_cur = [NEG_INF_I16; WIDTH];

    // Row 0: free start anywhere along reference
    for (b, slot) in h_prev.iter_mut().enumerate() {
        let j = diag_offset + (b as i32 - BAND as i32);
        if j >= 0 && j <= rlen as i32 {
            *slot = 0;
        }
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    // Self-padded Kogge-Stone buffer `[0..BUF]` where `BUF == PAD + WIDTH`
    let mut ks_e = [NEG_INF_I16; BUF];
    let mut ks_tmp = [NEG_INF_I16; BUF];
    let mut h_no_e = [NEG_INF_I16; WIDTH];
    let mut tb_pre = [0u8; WIDTH];

    for i in 1..=qlen {
        let qb = q[i - 1];
        let row_off = i * WIDTH;
        let base_j = (i as i32) + diag_offset - (BAND as i32);
        let restart_pen = if i > 1 { clip_pen } else { 0 };

        // Compute valid contiguous band range `b_lo..b_hi` ONCE per row (zero branches in inner loop!)
        let b_lo = (1 - base_j).clamp(0, WIDTH as i32) as usize;
        let b_hi = (rlen as i32 - base_j + 1).clamp(0, WIDTH as i32) as usize;
        if b_lo >= b_hi {
            h_prev.fill(NEG_INF_I16);
            f_prev.fill(NEG_INF_I16);
            if !SCORE_ONLY {
                dp_tb[row_off..row_off + WIDTH].fill(0);
            }
            continue;
        }
        if b_lo > 0 {
            h_no_e[..b_lo].fill(NEG_INF_I16);
            f_cur[..b_lo].fill(NEG_INF_I16);
            if !SCORE_ONLY {
                tb_pre[..b_lo].fill(0);
            }
        }
        if b_hi < WIDTH {
            h_no_e[b_hi..].fill(NEG_INF_I16);
            f_cur[b_hi..].fill(NEG_INF_I16);
            if !SCORE_ONLY {
                tb_pre[b_hi..].fill(0);
            }
        }

        // Step 1: branchless vectorizable diagonal (H_diag) + vertical insertion (F) + local restart
        let r_start = (base_j + b_lo as i32 - 1) as usize;
        let r_slice = &r[r_start..r_start + (b_hi - b_lo)];
        if i > 1 {
            for (k, &rb) in r_slice.iter().enumerate() {
                let b = b_lo + k;
                let sub = if HAS_N && (qb == b'N' || rb == b'N') {
                    ambig_sc
                } else if qb == rb {
                    match_sc
                } else {
                    mm_pen
                };
                let h_diag = h_prev[b].saturating_add(sub).max(NEG_INF_I16);
                let (f_val, f_ext_bit) = if b + 1 < WIDTH {
                    let open = h_prev[b + 1].saturating_add(gap_oe).max(NEG_INF_I16);
                    let ext = f_prev[b + 1].saturating_add(gap_e).max(NEG_INF_I16);
                    if ext >= open {
                        (ext, 1u8 << 3)
                    } else {
                        (open, 0u8)
                    }
                } else {
                    (NEG_INF_I16, 0u8)
                };
                f_cur[b] = f_val;
                let local_start = restart_pen.saturating_add(sub);
                if SCORE_ONLY {
                    h_no_e[b] = h_diag.max(f_val).max(local_start);
                } else {
                    let mut val = h_diag;
                    let mut src = 1u8;
                    if f_val > val {
                        val = f_val;
                        src = 2u8;
                    }
                    if local_start > val {
                        val = local_start;
                        src = 0u8;
                    }
                    h_no_e[b] = val;
                    tb_pre[b] = src | f_ext_bit;
                }
            }
        } else {
            for (k, &rb) in r_slice.iter().enumerate() {
                let b = b_lo + k;
                let sub = if HAS_N && (qb == b'N' || rb == b'N') {
                    ambig_sc
                } else if qb == rb {
                    match_sc
                } else {
                    mm_pen
                };
                let h_diag = h_prev[b].saturating_add(sub).max(NEG_INF_I16);
                f_cur[b] = NEG_INF_I16;
                if SCORE_ONLY {
                    h_no_e[b] = h_diag.max(sub);
                } else {
                    let (val, src) = if sub > h_diag { (sub, 0u8) } else { (h_diag, 1u8) };
                    h_no_e[b] = val;
                    tb_pre[b] = src;
                }
            }
        }

        // Step 2: Self-padded Kogge-Stone horizontal E prefix-max (vectorized i16 SIMD!)
        ks_e[..PAD + 1].fill(NEG_INF_I16);
        let e_lo = b_lo.max(1);
        for b in 1..e_lo {
            ks_e[PAD + b] = NEG_INF_I16;
        }
        for b in e_lo..b_hi {
            ks_e[PAD + b] = h_no_e[b - 1].saturating_add(gap_oe).max(NEG_INF_I16);
        }
        for b in b_hi..WIDTH {
            ks_e[PAD + b] = NEG_INF_I16;
        }
        // Shift 1
        for k in PAD..BUF {
            ks_tmp[k] = ks_e[k].max(ks_e[k - 1].saturating_add(g1));
        }
        // Shift 2
        for k in PAD..BUF {
            ks_e[k] = ks_tmp[k].max(ks_tmp[k - 2].saturating_add(g2));
        }
        // Shift 4
        for k in PAD..BUF {
            ks_tmp[k] = ks_e[k].max(ks_e[k - 4].saturating_add(g4));
        }
        // Shift 8
        for k in PAD..BUF {
            ks_e[k] = ks_tmp[k].max(ks_tmp[k - 8].saturating_add(g8));
        }
        if BAND > 8 {
            // Shift 16
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 16].saturating_add(g16));
            }
            // Shift 32 (propagates full 63-cell distance >= WIDTH=49)
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 32].saturating_add(g32));
            }
        } else {
            // Shift 16 completes exact propagation for WIDTH=17 (`<= 31`)
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 16].saturating_add(g16));
            }
            ks_e[PAD..BUF].copy_from_slice(&ks_tmp[PAD..BUF]);
        }

        // Step 3: Merge E into H, record traceback bits (skipped in SCORE_ONLY!), and update best endpoint
        let end_clip_pen = if i == qlen { 0i32 } else { cfg.clip_penalty };
        if b_lo > 0 {
            h_cur[..b_lo].fill(NEG_INF_I16);
        }
        if b_hi < WIDTH {
            h_cur[b_hi..].fill(NEG_INF_I16);
        }
        if SCORE_ONLY {
            for b in b_lo..b_hi {
                let best = ks_e[PAD + b].max(h_no_e[b]);
                h_cur[b] = best;
                let end_sc = (best as i32) + end_clip_pen;
                if end_sc > best_score {
                    best_score = end_sc;
                    best_i = i;
                    best_j = (base_j + b as i32) as usize;
                }
            }
        } else {
            let tb_row = &mut dp_tb[row_off..row_off + WIDTH];
            if b_lo > 0 {
                tb_row[..b_lo].fill(0);
            }
            if b_hi < WIDTH {
                tb_row[b_hi..].fill(0);
            }
            for b in b_lo..b_hi {
                let e_val = ks_e[PAD + b];
                let open_from_left = if b > 0 {
                    h_no_e[b - 1].saturating_add(gap_oe).max(NEG_INF_I16)
                } else {
                    NEG_INF_I16
                };
                let e_ext_bit = if e_val > open_from_left { 1u8 << 2 } else { 0u8 };
                let (best, tb_byte) = if e_val > h_no_e[b] {
                    (e_val, 3u8 | e_ext_bit | (tb_pre[b] & (1u8 << 3)))
                } else {
                    (h_no_e[b], tb_pre[b] | e_ext_bit)
                };
                h_cur[b] = best;
                tb_row[b] = tb_byte;

                let end_sc = (best as i32) + end_clip_pen;
                if end_sc > best_score {
                    best_score = end_sc;
                    best_i = i;
                    best_j = (base_j + b as i32) as usize;
                }
            }
        }

        std::mem::swap(&mut h_prev, &mut h_cur);
        std::mem::swap(&mut f_prev, &mut f_cur);
    }

    if best_score < min_score || best_score <= 0 || best_i == 0 {
        return None;
    }

    if SCORE_ONLY {
        let ref_len = best_i.min(best_j).max(1);
        let ref_start = best_j.saturating_sub(ref_len);
        return Some(LinearHit {
            score: best_score,
            ref_start,
            ref_len,
            mismatches: 0,
            indels: 0,
            left_clip: 0,
            right_clip: 0,
            cigar: SmallVec::new(),
        });
    }

    traceback_banded_gotoh(q, r, diag_offset, BAND, dp_tb, best_score, best_i, best_j)
}

/// Zero-allocation `i32` fallback banded Gotoh DP for custom band widths or long reads.
#[allow(clippy::too_many_arguments)]
fn extend_banded_gotoh_i32(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    min_score: i32,
    cfg: &AlignConfig,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<LinearHit> {
    let qlen = q.len();
    let rlen = r.len();
    let band = cfg.band_width.max(8);
    let width = 2 * band + 1;
    let gap_oe = cfg.gap_open + cfg.gap_extend;
    let gap_e = cfg.gap_extend;

    dp_h.clear();
    dp_h.resize(width, NEG_INF_I32);
    dp_prev_h.clear();
    dp_prev_h.resize(width, NEG_INF_I32);
    dp_f.clear();
    dp_f.resize(width, NEG_INF_I32);
    dp_prev_f.clear();
    dp_prev_f.resize(width, NEG_INF_I32);
    dp_tb.clear();
    dp_tb.resize((qlen + 1) * width, 0u8);

    for (b_idx, slot) in dp_h.iter_mut().enumerate().take(width) {
        let j = diag_offset + (b_idx as i32 - band as i32);
        if j >= 0 && j <= rlen as i32 {
            *slot = 0;
        }
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=qlen {
        std::mem::swap(dp_prev_h, dp_h);
        std::mem::swap(dp_prev_f, dp_f);
        let qb = q[i - 1];
        let row_off = i * width;
        let mut e_cur = NEG_INF_I32;

        for b_idx in 0..width {
            let j = (i as i32) + diag_offset + (b_idx as i32 - band as i32);
            if j <= 0 || j > rlen as i32 {
                dp_h[b_idx] = NEG_INF_I32;
                dp_f[b_idx] = NEG_INF_I32;
                e_cur = NEG_INF_I32;
                dp_tb[row_off + b_idx] = 0;
                continue;
            }

            let ju = j as usize;
            let rb = r[ju - 1];
            let sub = if qb == b'N' || rb == b'N' {
                cfg.ambig_score
            } else if qb == rb {
                cfg.match_score
            } else {
                cfg.mismatch_penalty
            };

            let h_diag = if dp_prev_h[b_idx] > NEG_INF_I32 / 2 {
                dp_prev_h[b_idx] + sub
            } else {
                NEG_INF_I32
            };

            let (f_val, f_ext_bit) = if i > 1 && b_idx + 1 < width {
                let open = if dp_prev_h[b_idx + 1] > NEG_INF_I32 / 2 {
                    dp_prev_h[b_idx + 1] + gap_oe
                } else {
                    NEG_INF_I32
                };
                let ext = if dp_prev_f[b_idx + 1] > NEG_INF_I32 / 2 {
                    dp_prev_f[b_idx + 1] + gap_e
                } else {
                    NEG_INF_I32
                };
                if ext >= open {
                    (ext, 1u8 << 3)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF_I32, 0u8)
            };
            dp_f[b_idx] = f_val;

            let (e_val, e_ext_bit) = if b_idx > 0 && ju > 1 {
                let open = if dp_h[b_idx - 1] > NEG_INF_I32 / 2 {
                    dp_h[b_idx - 1] + gap_oe
                } else {
                    NEG_INF_I32
                };
                let ext = if e_cur > NEG_INF_I32 / 2 {
                    e_cur + gap_e
                } else {
                    NEG_INF_I32
                };
                if ext >= open {
                    (ext, 1u8 << 2)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF_I32, 0u8)
            };
            e_cur = e_val;

            let local_start = if i > 1 { cfg.clip_penalty + sub } else { sub };
            let mut best = h_diag;
            let mut src = 1u8;
            if f_val > best {
                best = f_val;
                src = 2u8;
            }
            if e_val > best {
                best = e_val;
                src = 3u8;
            }
            if local_start > best {
                best = local_start;
                src = 0u8;
            }

            dp_h[b_idx] = best;
            dp_tb[row_off + b_idx] = src | e_ext_bit | f_ext_bit;

            let end_score = if i == qlen { best } else { best + cfg.clip_penalty };
            if end_score > best_score {
                best_score = end_score;
                best_i = i;
                best_j = ju;
            }
        }
    }

    if best_score < min_score || best_score <= 0 || best_i == 0 {
        return None;
    }

    traceback_banded_gotoh(q, r, diag_offset, band, dp_tb, best_score, best_i, best_j)
}

#[allow(clippy::too_many_arguments)]
fn traceback_banded_gotoh(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    band: usize,
    dp_tb: &[u8],
    best_score: i32,
    best_i: usize,
    best_j: usize,
) -> Option<LinearHit> {
    let qlen = q.len();
    let width = 2 * band + 1;
    let mut ops_rev: SmallVec<[CigarOp; 8]> = SmallVec::new();
    let right_clip = (qlen - best_i) as u16;
    if right_clip > 0 {
        ops_rev.push(CigarOp::SoftClip(right_clip));
    }

    let mut ci = best_i;
    let mut cj = best_j;
    let mut state = 0u8;
    let mut mismatches = 0u16;
    let mut indels = 0u16;

    while ci > 0 && cj > 0 {
        let b_signed = (cj as i32) - (ci as i32) - diag_offset + (band as i32);
        if b_signed < 0 || b_signed >= width as i32 {
            break;
        }
        let b_idx = b_signed as usize;
        let tb = dp_tb[ci * width + b_idx];
        match state {
            0 => match tb & 0x03 {
                0 => {
                    if q[ci - 1] != r[cj - 1] && q[ci - 1] != b'N' && r[cj - 1] != b'N' {
                        mismatches += 1;
                    }
                    push_cigar(&mut ops_rev, CigarOp::Match(1));
                    ci -= 1;
                    cj -= 1;
                    break;
                }
                1 => {
                    if q[ci - 1] != r[cj - 1] && q[ci - 1] != b'N' && r[cj - 1] != b'N' {
                        mismatches += 1;
                    }
                    push_cigar(&mut ops_rev, CigarOp::Match(1));
                    ci -= 1;
                    cj -= 1;
                }
                2 => {
                    push_cigar(&mut ops_rev, CigarOp::Ins(1));
                    indels += 1;
                    let ext = (tb & (1 << 3)) != 0;
                    ci -= 1;
                    state = if ext { 2 } else { 0 };
                }
                _ => {
                    push_cigar(&mut ops_rev, CigarOp::Del(1));
                    indels += 1;
                    let ext = (tb & (1 << 2)) != 0;
                    cj -= 1;
                    state = if ext { 1 } else { 0 };
                }
            },
            1 => {
                let ext = (tb & (1 << 2)) != 0;
                push_cigar(&mut ops_rev, CigarOp::Del(1));
                indels += 1;
                cj -= 1;
                state = if ext { 1 } else { 0 };
            }
            _ => {
                let ext = (tb & (1 << 3)) != 0;
                push_cigar(&mut ops_rev, CigarOp::Ins(1));
                indels += 1;
                ci -= 1;
                state = if ext { 2 } else { 0 };
            }
        }
    }

    let mut left_clip = ci as u16;
    if left_clip > 0 {
        ops_rev.push(CigarOp::SoftClip(left_clip));
    }
    ops_rev.reverse();

    // Sanitize any boundary D/I adjacent to SoftClip so CIGAR always starts/ends with M inside clips
    let mut ref_start = cj;
    let mut ref_len = best_j.saturating_sub(cj);
    let mut clean: SmallVec<[CigarOp; 8]> = SmallVec::new();
    let mut seen_match = false;
    for op in ops_rev {
        if !seen_match {
            match op {
                CigarOp::SoftClip(n) => push_cigar(&mut clean, CigarOp::SoftClip(n)),
                CigarOp::Ins(n) => {
                    left_clip = left_clip.saturating_add(n);
                    indels = indels.saturating_sub(n);
                    push_cigar(&mut clean, CigarOp::SoftClip(n));
                }
                CigarOp::Del(n) => {
                    ref_start += n as usize;
                    ref_len = ref_len.saturating_sub(n as usize);
                    indels = indels.saturating_sub(n);
                }
                CigarOp::Match(n) => {
                    seen_match = true;
                    push_cigar(&mut clean, CigarOp::Match(n));
                }
            }
        } else {
            push_cigar(&mut clean, op);
        }
    }
    if !seen_match || ref_len == 0 {
        return None;
    }

    Some(LinearHit {
        score: best_score,
        ref_start,
        ref_len,
        mismatches,
        indels,
        left_clip,
        right_clip,
        cigar: clean,
    })
}

#[inline]
fn push_cigar(ops: &mut SmallVec<[CigarOp; 8]>, op: CigarOp) {
    if let Some(last) = ops.last_mut() {
        match (last, op) {
            (CigarOp::Match(a), CigarOp::Match(b)) => {
                *a = a.saturating_add(b);
                return;
            }
            (CigarOp::Ins(a), CigarOp::Ins(b)) => {
                *a = a.saturating_add(b);
                return;
            }
            (CigarOp::Del(a), CigarOp::Del(b)) => {
                *a = a.saturating_add(b);
                return;
            }
            (CigarOp::SoftClip(a), CigarOp::SoftClip(b)) => {
                *a = a.saturating_add(b);
                return;
            }
            _ => {}
        }
    }
    ops.push(op);
}

#[allow(clippy::too_many_arguments)]
fn score_candidate(
    idx: &MmapIndex,
    is_decoy: bool,
    cand: &SeedCandidate,
    q: &[u8],
    min_score: i32,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<(u32, LinearHit)> {
    let contig_len = if is_decoy {
        idx.decoys()[cand.contig_id as usize].len as usize
    } else {
        idx.targets()[cand.contig_id as usize].seq_len as usize
    };
    let pad = (cfg.band_width + 8) as i32;
    let win_start = (cand.diag - pad).max(0) as usize;
    let win_end = (cand.diag + q.len() as i32 + pad)
        .min(contig_len as i32)
        .max(win_start as i32) as usize;
    if win_end <= win_start {
        return None;
    }

    if is_decoy {
        idx.unpack_decoy_slice(cand.contig_id, win_start as u32, win_end - win_start, ref_buf);
    } else {
        idx.unpack_target_slice(cand.contig_id, win_start as u32, win_end - win_start, ref_buf);
    }

    let rel_diag = cand.diag - win_start as i32;
    let ungapped = extend_ungapped(q, ref_buf, rel_diag, cfg);

    if let Some(ref u) = ungapped {
        // Provably optimal ungapped fast-path:
        // 1) <=1 mismatch with no internal clips (boundary clips at contig start/end cannot be
        //    improved by gapped alignment because no reference bases exist past the contig boundary).
        let boundary_only_clip = (u.left_clip == 0 || win_start + u.ref_start == 0)
            && (u.right_clip == 0 || win_start + u.ref_start + u.ref_len == contig_len);
        if u.mismatches <= 1 && boundary_only_clip {
            return Some((win_start as u32 + u.ref_start as u32, u.clone()));
        }
        // 2) <=4 mismatches with clean anchors and no diagonal shift (or <=2 mm).
        if u.left_clip == 0 && u.right_clip == 0 {
            if u.mismatches <= 2 && !cand.has_diag_shift {
                return Some((win_start as u32 + u.ref_start as u32, u.clone()));
            }
            if u.mismatches <= 4
                && (!cand.has_diag_shift || u.mismatches <= 2)
                && q.len() >= 16
                && u.ref_start + q.len() <= ref_buf.len()
            {
                let r_aln = &ref_buf[u.ref_start..u.ref_start + q.len()];
                let l_mm = q[..5].iter().zip(&r_aln[..5]).filter(|(a, b)| a != b).count();
                let r_mm = q[q.len() - 5..]
                    .iter()
                    .zip(&r_aln[q.len() - 5..])
                    .filter(|(a, b)| a != b)
                    .count();
                if l_mm <= 1 && r_mm <= 1 {
                    return Some((win_start as u32 + u.ref_start as u32, u.clone()));
                }
                if is_decoy && !cand.has_diag_shift {
                    return Some((win_start as u32 + u.ref_start as u32, u.clone()));
                }
            }
        }
        // 3) Clean local ungapped alignment with adapter/poly-G/pigeonhole-verified clip tail
        //    (or <=1 bp edge clip on targets, or <=5 bp edge clip on decoys).
        if !cand.has_diag_shift && u.mismatches <= 2 && u.ref_len >= 50 {
            let max_tiny_clip: u16 = if is_decoy { 5 } else { 1 };
            let l_ok = u.left_clip <= max_tiny_clip
                || win_start + u.ref_start == 0
                || is_non_indel_clip_tail(&q[..u.left_clip as usize]);
            let r_ok = u.right_clip <= max_tiny_clip
                || win_start + u.ref_start + u.ref_len == contig_len
                || is_non_indel_clip_tail(&q[q.len() - u.right_clip as usize..]);
            if l_ok && r_ok {
                return Some((win_start as u32 + u.ref_start as u32, u.clone()));
            }
        }
        // Fast junk-seed prefilter: a non-pair-boosted low-hit minimizer candidate on a >=70 bp read
        // whose ungapped alignment has low exact base identity is a random/Alu partial collision;
        // skip expensive full banded Gotoh DP!
        if !cand.pair_boosted
            && q.len() >= 70
            && (cand.hit_count <= 3 || (is_decoy && cand.hit_count <= 4))
        {
            let matches = u.ref_len.saturating_sub(u.mismatches as usize);
            let min_pct = if is_decoy { 50 } else { 44 };
            if matches * 100 < q.len() * min_pct {
                return Some((win_start as u32 + u.ref_start as u32, u.clone()));
            }
        }
    }

    let gapped = {
        let need_wide = cand.has_diag_shift;
        let dp_min = ungapped.as_ref().map(|u| u.score + 1).unwrap_or(min_score).max(min_score);
        let fast = extend_banded_gotoh(
            q, ref_buf, rel_diag, need_wide, is_decoy, dp_min, cfg, dp_h, dp_prev_h, dp_f,
            dp_prev_f, dp_tb,
        );
        // If fast ±8 band hit a clip/mismatches (or failed to improve a clipped/mismatched
        // ungapped hit because the indel exceeds ±8 bp) on a strong target seed cluster,
        // re-run with full ±24 band so 9..24 bp indels are captured cleanly in the CIGAR!
        let needs_wide_retry = !is_decoy
            && !need_wide
            && cand.hit_count >= 4
            && (fast
                .as_ref()
                .is_some_and(|h| h.left_clip >= 6 || h.right_clip >= 6 || h.mismatches >= 4)
                || (fast.is_none()
                    && ungapped
                        .as_ref()
                        .is_some_and(|u| u.left_clip >= 6 || u.right_clip >= 6 || u.mismatches >= 4)));
        if needs_wide_retry {
            extend_banded_gotoh(
                q, ref_buf, rel_diag, true, false, dp_min, cfg, dp_h, dp_prev_h, dp_f, dp_prev_f,
                dp_tb,
            )
            .or(fast)
        } else {
            fast
        }
    };
    let chosen = match (ungapped, gapped) {
        (Some(u), Some(g)) => {
            if g.score > u.score {
                g
            } else {
                u
            }
        }
        (Some(u), None) => u,
        (None, Some(g)) => g,
        (None, None) => return None,
    };

    Some((win_start as u32 + chosen.ref_start as u32, chosen))
}

#[inline]
fn ensure_rc<'a>(raw: &[u8], rc_buf: &'a mut Vec<u8>, rc_ready: &mut bool) -> &'a [u8] {
    if !*rc_ready {
        rc_buf.clear();
        append_revcomp_normalized(raw, rc_buf);
        *rc_ready = true;
    }
    rc_buf.as_slice()
}

#[allow(clippy::too_many_arguments)]
fn extend_target_candidates(
    idx: &MmapIndex,
    raw: &[u8],
    fwd: &[u8],
    rc: &mut Vec<u8>,
    rc_ready: &mut bool,
    seed: &SeedScratch,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
    out_hits: &mut SmallVec<[ReadAlignment; 4]>,
) {
    out_hits.clear();
    let max_possible = (fwd.len() as i32) * cfg.match_score;
    let min_score = ((max_possible as f32) * cfg.min_score_frac).round() as i32;
    let mut best_score = i32::MIN;
    let mut best_hits_count = 0u16;

    for cand in &seed.target_candidates {
        if best_score >= min_score && !cand.pair_boosted {
            if best_hits_count >= 4 && cand.hit_count <= 1 {
                break;
            }
            if best_score >= max_possible - 24
                && best_hits_count >= 10
                && (cand.hit_count as u32) * 4 < (best_hits_count as u32)
            {
                break;
            }
        }
        let q: &[u8] = if cand.is_rc {
            ensure_rc(raw, rc, rc_ready)
        } else {
            fwd
        };
        if let Some((local_start, hit)) = score_candidate(
            idx, false, cand, q, min_score, cfg, ref_buf, dp_h, dp_prev_h, dp_f, dp_prev_f, dp_tb,
        ) {
            if hit.score >= min_score {
                let t = &idx.targets()[cand.contig_id as usize];
                let aln = ReadAlignment {
                    target_id: cand.contig_id,
                    chrom_id: t.chrom_id,
                    local_start,
                    genomic_start: t.padded_start + local_start,
                    ref_len: hit.ref_len as u32,
                    is_rc: cand.is_rc,
                    score: hit.score,
                    second_best_score: 0,
                    decoy_best_score: 0,
                    mapq: 60,
                    mismatches: hit.mismatches,
                    indels: hit.indels,
                    left_clip: hit.left_clip,
                    right_clip: hit.right_clip,
                    cigar: hit.cigar,
                };
                if aln.score > best_score {
                    best_score = aln.score;
                    best_hits_count = cand.hit_count;
                }
                // Merge shifted self-hits (<=48 bp) on the SAME target & strand so VNTR / ITD
                // repeats never artificially compete against themselves as AS2!
                let dup = out_hits.iter_mut().find(|x| {
                    x.target_id == aln.target_id
                        && x.is_rc == aln.is_rc
                        && x.local_start.abs_diff(aln.local_start) <= 48
                });
                if let Some(prev) = dup {
                    if aln.score > prev.score {
                        *prev = aln;
                    }
                } else {
                    out_hits.push(aln);
                }
            }
        }
    }

    out_hits.sort_unstable_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| a.target_id.cmp(&b.target_id))
            .then_with(|| a.local_start.cmp(&b.local_start))
    });
}

#[allow(clippy::too_many_arguments)]
fn extend_decoy_candidates_seeded(
    idx: &MmapIndex,
    raw: &[u8],
    fwd: &[u8],
    rc: &mut Vec<u8>,
    rc_ready: &mut bool,
    seed: &SeedScratch,
    target_best_score: i32,
    target_best_hits: u16,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
    out_decoys: &mut SmallVec<[DecoyScoredHit; 4]>,
) -> i32 {
    out_decoys.clear();
    if idx.decoys().is_empty() || seed.decoy_candidates.is_empty() {
        return 0;
    }
    let max_possible = (fwd.len() as i32) * cfg.match_score;
    let min_score = ((max_possible as f32) * cfg.min_score_frac).round() as i32;
    let mut best = 0i32;
    let mut best_hits = 0u16;
    let mut min_decoy_hits = if fwd.len() >= 60 { 2u16 } else { 1u16 };
    if target_best_score >= max_possible - 24 && target_best_hits >= 10 {
        min_decoy_hits = min_decoy_hits.max((target_best_hits / 4).max(3));
    }

    for dcand in &seed.decoy_candidates {
        if !dcand.pair_boosted && dcand.hit_count < min_decoy_hits {
            break;
        }
        if !dcand.pair_boosted && best >= min_score && best_hits >= 5 && dcand.hit_count <= 2 {
            break;
        }
        if !dcand.pair_boosted
            && best > target_best_score
            && best_hits >= 10
            && (dcand.hit_count as u32) * 2 < (best_hits as u32)
        {
            break;
        }
        let q: &[u8] = if dcand.is_rc {
            ensure_rc(raw, rc, rc_ready)
        } else {
            fwd
        };
        if let Some((local_start, hit)) = score_candidate(
            idx, true, dcand, q, min_score, cfg, ref_buf, dp_h, dp_prev_h, dp_f, dp_prev_f, dp_tb,
        ) {
            if hit.score >= min_score {
                if hit.score > best {
                    best = hit.score;
                    best_hits = dcand.hit_count;
                }
                out_decoys.push(DecoyScoredHit {
                    decoy_id: dcand.contig_id,
                    local_start,
                    ref_len: hit.ref_len as u32,
                    is_rc: dcand.is_rc,
                    score: hit.score,
                });
            }
        }
    }
    best
}

/// Align a single-end DNA read against `.sidx` with competitive decoy validation & calibrated MAPQ.
pub fn align_single_read(
    idx: &MmapIndex,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> SingleAlignOutcome {
    if raw_seq.len() < idx.header().minimizer_k as usize {
        return SingleAlignOutcome::Unmapped;
    }
    scratch.r1_fwd.clear();
    append_normalized(raw_seq, &mut scratch.r1_fwd);
    let mut r1_rc_ready = false;

    let max_possible = (scratch.r1_fwd.len() as i32) * cfg.match_score;
    let min_score = ((max_possible as f32) * cfg.min_score_frac).round() as i32;
    let mut hits: SmallVec<[ReadAlignment; 4]> = SmallVec::new();
    let mut decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();

    collect_target_seeds(idx, &scratch.r1_fwd, cfg.max_target_candidates, &mut scratch.seed_r1);
    extend_target_candidates(
        idx,
        raw_seq,
        &scratch.r1_fwd,
        &mut scratch.r1_rc,
        &mut r1_rc_ready,
        &scratch.seed_r1,
        cfg,
        &mut scratch.ref_buf,
        &mut scratch.dp_h,
        &mut scratch.dp_prev_h,
        &mut scratch.dp_f,
        &mut scratch.dp_prev_f,
        &mut scratch.dp_tb,
        &mut hits,
    );

    if hits.is_empty() {
        // Completely off-target read: fast seed-only decoy classification (avoids Gotoh DP!)
        if !idx.decoys().is_empty() {
            collect_decoy_seeds(idx, scratch.r1_fwd.len(), 2, &mut scratch.seed_r1);
            let min_h = if scratch.r1_fwd.len() >= 60 { 3u16 } else { 2u16 };
            if scratch
                .seed_r1
                .decoy_candidates
                .first()
                .is_some_and(|c| c.hit_count >= min_h)
            {
                return SingleAlignOutcome::OffTargetDecoy { decoy_score: min_score };
            }
        }
        return SingleAlignOutcome::Unmapped;
    }

    let min_decoy_coll = if scratch.r1_fwd.len() >= 60 { 2u16 } else { 1u16 };
    let need_decoy = if idx.has_decoy_bitmap() {
        idx.target_range_has_decoy(
            hits[0].target_id,
            hits[0].local_start,
            hits[0].local_start + hits[0].ref_len,
        ) || scratch.seed_r1.decoy_collision_hits >= 4
    } else {
        scratch.seed_r1.decoy_collision_hits >= min_decoy_coll
    };
    let t_best_score = hits[0].score;
    let t_best_hits = scratch.seed_r1.target_candidates.first().map(|c| c.hit_count).unwrap_or(0);
    let decoy_best = if need_decoy && !idx.decoys().is_empty() {
        collect_decoy_seeds(idx, scratch.r1_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r1);
        extend_decoy_candidates_seeded(
            idx,
            raw_seq,
            &scratch.r1_fwd,
            &mut scratch.r1_rc,
            &mut r1_rc_ready,
            &scratch.seed_r1,
            t_best_score,
            t_best_hits,
            cfg,
            &mut scratch.ref_buf,
            &mut scratch.dp_h,
            &mut scratch.dp_prev_h,
            &mut scratch.dp_f,
            &mut scratch.dp_prev_f,
            &mut scratch.dp_tb,
            &mut decoys,
        )
    } else {
        0
    };

    if decoy_best > hits[0].score {
        return SingleAlignOutcome::OffTargetDecoy { decoy_score: decoy_best };
    }

    let second_target = hits.get(1).map(|h| h.score).unwrap_or(0);
    let as2 = second_target.max(decoy_best);
    let best_sc = hits[0].score;
    let near_ties = hits.iter().filter(|h| best_sc - h.score <= 4).count() as u32
        + u32::from(decoy_best > 0 && best_sc - decoy_best <= 4);

    let mut best = hits.swap_remove(0);
    best.second_best_score = as2;
    best.decoy_best_score = decoy_best;
    best.mapq = compute_mapq(best.score, as2, max_possible, near_ties);
    SingleAlignOutcome::Mapped(best)
}

/// Anchored cross-target mate rescue: searches `anchor.target_id` AND neighboring targets on
/// `anchor.chrom_id` within `max_insert_size` using multi-hit 11-mer probing + ungapped/Gotoh DP.
#[allow(clippy::too_many_arguments)]
fn rescue_mate_near(
    idx: &MmapIndex,
    anchor: &ReadAlignment,
    mate_raw: &[u8],
    mate_fwd: &[u8],
    mate_rc: &mut Vec<u8>,
    mate_rc_ready: &mut bool,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<ReadAlignment> {
    let mate_is_rc = !anchor.is_rc;
    let q: &[u8] = if mate_is_rc {
        ensure_rc(mate_raw, mate_rc, mate_rc_ready)
    } else {
        mate_fwd
    };
    let min_score = ((q.len() as i32 * cfg.match_score) as f32 * cfg.min_score_frac).round() as i32;
    let max_ins = cfg.max_insert_size;

    let (g_win_s, g_win_e) = if !anchor.is_rc {
        (anchor.genomic_start, anchor.genomic_start.saturating_add(max_ins))
    } else {
        let a_end = anchor.genomic_start + anchor.ref_len.saturating_sub(1);
        (a_end.saturating_sub(max_ins), a_end)
    };

    // Inspect anchor.target_id and up to ±2 neighboring targets on the same chromosome
    let chrom = &idx.chroms()[anchor.chrom_id as usize];
    let first_t = chrom.first_target;
    let end_t = first_t + chrom.num_targets;
    let t_lo = anchor.target_id.saturating_sub(2).max(first_t);
    let t_hi = (anchor.target_id + 2).min(end_t.saturating_sub(1));

    let mut best_rescued: Option<ReadAlignment> = None;
    for tid in t_lo..=t_hi {
        let t = &idx.targets()[tid as usize];
        let ov_s = g_win_s.max(t.padded_start);
        let ov_e = g_win_e.min(t.padded_end);
        if ov_e < ov_s + 20 {
            continue;
        }
        let local_s = (ov_s - t.padded_start) as usize;
        let local_e = (ov_e - t.padded_start + 1) as usize;
        idx.unpack_target_slice(tid, local_s as u32, local_e - local_s, ref_buf);

        let diags = find_candidate_local_diags(q, ref_buf);
        for diag in diags {
            // Try fast ungapped check first before wide ±24 Gotoh DP!
            let ug = extend_ungapped(q, ref_buf, diag, cfg);
            let hit_opt = if let Some(ref u) = ug {
                if u.left_clip == 0 && u.right_clip == 0 && u.mismatches <= 2 {
                    ug
                } else {
                    let dp_min = u.score.max(min_score - 1) + 1;
                    match extend_banded_gotoh(
                        q, ref_buf, diag, true, false, dp_min, cfg, dp_h, dp_prev_h, dp_f,
                        dp_prev_f, dp_tb,
                    ) {
                        Some(g) => Some(g),
                        None => ug,
                    }
                }
            } else {
                extend_banded_gotoh(
                    q, ref_buf, diag, true, false, min_score, cfg, dp_h, dp_prev_h, dp_f,
                    dp_prev_f, dp_tb,
                )
            };
            if let Some(hit) = hit_opt {
                if hit.score >= min_score
                    && best_rescued.as_ref().is_none_or(|prev| hit.score > prev.score)
                {
                    let local_start = local_s as u32 + hit.ref_start as u32;
                    best_rescued = Some(ReadAlignment {
                        target_id: tid,
                        chrom_id: t.chrom_id,
                        local_start,
                        genomic_start: t.padded_start + local_start,
                        ref_len: hit.ref_len as u32,
                        is_rc: mate_is_rc,
                        score: hit.score,
                        second_best_score: 0,
                        decoy_best_score: 0,
                        mapq: anchor.mapq,
                        mismatches: hit.mismatches,
                        indels: hit.indels,
                        left_clip: hit.left_clip,
                        right_clip: hit.right_clip,
                        cigar: hit.cigar,
                    });
                }
            }
        }
    }
    best_rescued
}

/// Probe 3 well-spaced 11-mers across `q` and return up to 4 distinct candidate diagonals in `r`.
fn find_candidate_local_diags(q: &[u8], r: &[u8]) -> SmallVec<[i32; 4]> {
    let mut diags: SmallVec<[i32; 4]> = SmallVec::new();
    if q.len() < 15 || r.len() < 15 {
        return diags;
    }
    let probes = [0usize, q.len() / 2 - 5, q.len().saturating_sub(11)];
    for &p in &probes {
        let needle = &q[p..p + 11];
        if needle.contains(&b'N') {
            continue;
        }
        for hit_pos in memchr::memmem::find_iter(r, needle).take(3) {
            let d = hit_pos as i32 - p as i32;
            if !diags.iter().any(|&prev| (prev - d).abs() <= 16) {
                diags.push(d);
                if diags.len() >= 4 {
                    return diags;
                }
            }
        }
    }
    diags
}

/// Compute concordant FR decoy pair score (same `decoy_id`, opposite strands, FR within
/// `max_insert_size`). Falls back to penalized unpaired sum only if no concordant decoy pair exists.
fn best_concordant_decoy_pair_score(
    d1: &[DecoyScoredHit],
    d2: &[DecoyScoredHit],
    best_d1: i32,
    best_d2: i32,
    cfg: &AlignConfig,
) -> i32 {
    let mut best_conc = 0i32;
    for a1 in d1 {
        for a2 in d2 {
            if a1.decoy_id != a2.decoy_id || a1.is_rc == a2.is_rc {
                continue;
            }
            let (left_s, right_s, right_e) = if !a1.is_rc {
                (a1.local_start, a2.local_start, a2.local_start + a2.ref_len.saturating_sub(1))
            } else {
                (a2.local_start, a1.local_start, a1.local_start + a1.ref_len.saturating_sub(1))
            };
            // Strict FR check (allowing <=10 bp adapter read-through, rejecting RF outies)
            if right_s.saturating_add(10) < left_s || right_e < left_s {
                continue;
            }
            let ins = right_e - left_s + 1;
            if ins <= cfg.max_insert_size {
                best_conc = best_conc.max(a1.score + a2.score);
            }
        }
    }
    if best_conc > 0 {
        best_conc
    } else if best_d1 > 0 && best_d2 > 0 {
        // `unpaired_decoy_penalty` is negative (default `-25`), so ADD it!
        (best_d1 + best_d2 + cfg.unpaired_decoy_penalty).max(0)
    } else {
        0
    }
}

/// Align a paired-end DNA read pair `(raw_r1, raw_r2)` with `R1 ∩ R2` target intersection,
/// strict FR concordance, concordant competitive decoy validation, calibrated paired MAPQ,
/// and cross-target mate rescue.
pub fn align_paired_reads(
    idx: &MmapIndex,
    raw_r1: &[u8],
    raw_r2: &[u8],
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> PairedAlignOutcome {
    let k = idx.header().minimizer_k as usize;
    if raw_r1.len() < k || raw_r2.len() < k {
        return PairedAlignOutcome::Unmapped;
    }

    scratch.r1_fwd.clear();
    append_normalized(raw_r1, &mut scratch.r1_fwd);
    let mut r1_rc_ready = false;

    scratch.r2_fwd.clear();
    append_normalized(raw_r2, &mut scratch.r2_fwd);
    let mut r2_rc_ready = false;

    let max_r1 = (scratch.r1_fwd.len() as i32) * cfg.match_score;
    let max_r2 = (scratch.r2_fwd.len() as i32) * cfg.match_score;
    let min_r1 = ((max_r1 as f32) * cfg.min_score_frac).round() as i32;
    let min_r2 = ((max_r2 as f32) * cfg.min_score_frac).round() as i32;

    // Seed both mates first and run R1 ∩ R2 intersection prioritization BEFORE extension!
    collect_target_seeds(idx, &scratch.r1_fwd, cfg.max_target_candidates, &mut scratch.seed_r1);
    collect_target_seeds(idx, &scratch.r2_fwd, cfg.max_target_candidates, &mut scratch.seed_r2);
    boost_paired_target_intersection(idx, &mut scratch.seed_r1, &mut scratch.seed_r2, cfg.max_insert_size);

    let mut r1_hits: SmallVec<[ReadAlignment; 4]> = SmallVec::new();
    let mut r2_hits: SmallVec<[ReadAlignment; 4]> = SmallVec::new();

    extend_target_candidates(
        idx,
        raw_r1,
        &scratch.r1_fwd,
        &mut scratch.r1_rc,
        &mut r1_rc_ready,
        &scratch.seed_r1,
        cfg,
        &mut scratch.ref_buf,
        &mut scratch.dp_h,
        &mut scratch.dp_prev_h,
        &mut scratch.dp_f,
        &mut scratch.dp_prev_f,
        &mut scratch.dp_tb,
        &mut r1_hits,
    );
    extend_target_candidates(
        idx,
        raw_r2,
        &scratch.r2_fwd,
        &mut scratch.r2_rc,
        &mut r2_rc_ready,
        &scratch.seed_r2,
        cfg,
        &mut scratch.ref_buf,
        &mut scratch.dp_h,
        &mut scratch.dp_prev_h,
        &mut scratch.dp_f,
        &mut scratch.dp_prev_f,
        &mut scratch.dp_tb,
        &mut r2_hits,
    );

    // Anchored cross-target mate rescue if one mate mapped cleanly and the other failed seeding
    if cfg.enable_mate_rescue {
        if !r1_hits.is_empty() && r2_hits.is_empty() {
            if let Some(rescued) = rescue_mate_near(
                idx,
                &r1_hits[0],
                raw_r2,
                &scratch.r2_fwd,
                &mut scratch.r2_rc,
                &mut r2_rc_ready,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.dp_h,
                &mut scratch.dp_prev_h,
                &mut scratch.dp_f,
                &mut scratch.dp_prev_f,
                &mut scratch.dp_tb,
            ) {
                r2_hits.push(rescued);
            }
        } else if r1_hits.is_empty() && !r2_hits.is_empty() {
            if let Some(rescued) = rescue_mate_near(
                idx,
                &r2_hits[0],
                raw_r1,
                &scratch.r1_fwd,
                &mut scratch.r1_rc,
                &mut r1_rc_ready,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.dp_h,
                &mut scratch.dp_prev_h,
                &mut scratch.dp_f,
                &mut scratch.dp_prev_f,
                &mut scratch.dp_tb,
            ) {
                r1_hits.push(rescued);
            }
        }
    }

    // Fast off-target shortcut: if NEITHER mate mapped to any target (even after rescue),
    // classify OffTargetDecoy vs Unmapped via fast decoy seed hit-count without Gotoh DP!
    if r1_hits.is_empty() && r2_hits.is_empty() {
        if !idx.decoys().is_empty() {
            collect_decoy_seeds(idx, scratch.r1_fwd.len(), 2, &mut scratch.seed_r1);
            let min_h1 = if scratch.r1_fwd.len() >= 60 { 3u16 } else { 2u16 };
            if scratch
                .seed_r1
                .decoy_candidates
                .first()
                .is_some_and(|c| c.hit_count >= min_h1)
            {
                return PairedAlignOutcome::OffTargetDecoy;
            }
            collect_decoy_seeds(idx, scratch.r2_fwd.len(), 2, &mut scratch.seed_r2);
            let min_h2 = if scratch.r2_fwd.len() >= 60 { 3u16 } else { 2u16 };
            if scratch
                .seed_r2
                .decoy_candidates
                .first()
                .is_some_and(|c| c.hit_count >= min_h2)
            {
                return PairedAlignOutcome::OffTargetDecoy;
            }
        }
        return PairedAlignOutcome::Unmapped;
    }

    // Score all strict FR concordant target pairs FIRST so we know whether the winning pair
    // sits inside a unique target tile (0 decoy lookups!) or a paralogous tile!
    let mut best_pair: Option<(usize, usize, i32, u32, bool)> = None;
    let mut second_pair_score = 0i32;
    let mut near_ties = 0u32;

    for (i, a1) in r1_hits.iter().enumerate() {
        for (j, a2) in r2_hits.iter().enumerate() {
            if a1.chrom_id != a2.chrom_id || a1.is_rc == a2.is_rc {
                continue;
            }
            let (left_start, right_start, right_end, is_f1r2) = if !a1.is_rc {
                (a1.genomic_start, a2.genomic_start, a2.genomic_start + a2.ref_len.saturating_sub(1), true)
            } else {
                (a2.genomic_start, a1.genomic_start, a1.genomic_start + a1.ref_len.saturating_sub(1), false)
            };
            // Strict FR inward orientation check (rejects RF outie pairs while allowing <=10 bp read-through)
            if right_start.saturating_add(10) < left_start || right_end < left_start {
                continue;
            }
            let ins = right_end - left_start + 1;
            if ins > cfg.max_insert_size {
                continue;
            }
            let pscore = a1.score + a2.score;
            match best_pair {
                None => {
                    best_pair = Some((i, j, pscore, ins, is_f1r2));
                    near_ties = 1;
                }
                Some((_, _, cur_best, _, _)) => {
                    if pscore > cur_best {
                        second_pair_score = cur_best;
                        near_ties = if pscore - cur_best <= 4 { 2 } else { 1 };
                        best_pair = Some((i, j, pscore, ins, is_f1r2));
                    } else {
                        if pscore > second_pair_score {
                            second_pair_score = pscore;
                        }
                        if cur_best - pscore <= 4 {
                            near_ties += 1;
                        }
                    }
                }
            }
        }
    }

    let r1_best_score = r1_hits.first().map(|h| h.score).unwrap_or(0);
    let r1_best_hits = scratch.seed_r1.target_candidates.first().map(|c| c.hit_count).unwrap_or(0);
    let r2_best_score = r2_hits.first().map(|h| h.score).unwrap_or(0);
    let r2_best_hits = scratch.seed_r2.target_candidates.first().map(|c| c.hit_count).unwrap_or(0);

    if let Some((i, j, pscore, ins, is_f1r2)) = best_pair {
        let a1 = &r1_hits[i];
        let a2 = &r2_hits[j];
        let min_coll_r1 = if scratch.r1_fwd.len() >= 60 { 2u16 } else { 1u16 };
        let min_coll_r2 = if scratch.r2_fwd.len() >= 60 { 2u16 } else { 1u16 };
        let has_decoy_seed = scratch.seed_r1.decoy_collision_hits >= min_coll_r1
            || scratch.seed_r2.decoy_collision_hits >= min_coll_r2;
        let is_exact_pair = pscore == max_r1 + max_r2;
        let on_decoy_tile = !idx.has_decoy_bitmap()
            || idx.target_range_has_decoy(a1.target_id, a1.local_start, a1.local_start + a1.ref_len)
            || idx.target_range_has_decoy(a2.target_id, a2.local_start, a2.local_start + a2.ref_len);
        // Always check decoys for non-exact pairs on paralogous tiles (divergent pseudogene reads
        // carry paralog SNPs that miss target minimizers -> `decoy_collision_hits == 0` while matching
        // the decoy 100%!), while skipping all unique exons and exact non-colliding pairs.
        let need_decoy = !idx.decoys().is_empty()
            && ((on_decoy_tile && (!is_exact_pair || has_decoy_seed))
                || scratch.seed_r1.decoy_collision_hits >= 4
                || scratch.seed_r2.decoy_collision_hits >= 4);

        let mut decoy_r1 = 0i32;
        let mut decoy_r2 = 0i32;
        let mut decoy_pair_score = 0i32;
        if need_decoy {
            collect_decoy_seeds(idx, scratch.r1_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r1);
            collect_decoy_seeds(idx, scratch.r2_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r2);
            boost_paired_decoy_intersection(&mut scratch.seed_r1, &mut scratch.seed_r2, cfg.max_insert_size);
            let mut r1_decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();
            let mut r2_decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();
            decoy_r1 = extend_decoy_candidates_seeded(
                idx,
                raw_r1,
                &scratch.r1_fwd,
                &mut scratch.r1_rc,
                &mut r1_rc_ready,
                &scratch.seed_r1,
                r1_best_score,
                r1_best_hits,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.dp_h,
                &mut scratch.dp_prev_h,
                &mut scratch.dp_f,
                &mut scratch.dp_prev_f,
                &mut scratch.dp_tb,
                &mut r1_decoys,
            );
            decoy_r2 = extend_decoy_candidates_seeded(
                idx,
                raw_r2,
                &scratch.r2_fwd,
                &mut scratch.r2_rc,
                &mut r2_rc_ready,
                &scratch.seed_r2,
                r2_best_score,
                r2_best_hits,
                cfg,
                &mut scratch.ref_buf,
                &mut scratch.dp_h,
                &mut scratch.dp_prev_h,
                &mut scratch.dp_f,
                &mut scratch.dp_prev_f,
                &mut scratch.dp_tb,
                &mut r2_decoys,
            );
            decoy_pair_score = best_concordant_decoy_pair_score(&r1_decoys, &r2_decoys, decoy_r1, decoy_r2, cfg);
        }

        if decoy_pair_score > pscore {
            return PairedAlignOutcome::OffTargetDecoy;
        }
        let as2 = second_pair_score.max(decoy_pair_score);
        if decoy_pair_score > 0 && pscore - decoy_pair_score <= 4 {
            near_ties += 1;
        }
        let pair_mapq = compute_mapq(pscore, as2, max_r1 + max_r2, near_ties);
        let mut r1 = r1_hits.swap_remove(i);
        let mut r2 = r2_hits.swap_remove(j);
        r1.mapq = pair_mapq;
        r2.mapq = pair_mapq;
        r1.second_best_score = as2;
        r2.second_best_score = as2;
        r1.decoy_best_score = decoy_r1;
        r2.decoy_best_score = decoy_r2;
        return PairedAlignOutcome::Concordant {
            r1,
            r2,
            pair_score: pscore,
            pair_second_best: as2,
            pair_mapq,
            insert_size: ins,
            is_f1r2,
        };
    }

    // Fall back to discordant / single-mate mapped (validate decoys only on mates that need it!)
    let mut r1_decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();
    let mut r2_decoys: SmallVec<[DecoyScoredHit; 4]> = SmallVec::new();
    let need_d1 = !idx.decoys().is_empty()
        && r1_hits.first().is_some_and(|h| {
            if idx.has_decoy_bitmap() {
                idx.target_range_has_decoy(h.target_id, h.local_start, h.local_start + h.ref_len)
                    || scratch.seed_r1.decoy_collision_hits >= 4
            } else {
                scratch.seed_r1.decoy_collision_hits >= if scratch.r1_fwd.len() >= 60 { 2 } else { 1 }
            }
        });
    let need_d2 = !idx.decoys().is_empty()
        && r2_hits.first().is_some_and(|h| {
            if idx.has_decoy_bitmap() {
                idx.target_range_has_decoy(h.target_id, h.local_start, h.local_start + h.ref_len)
                    || scratch.seed_r2.decoy_collision_hits >= 4
            } else {
                scratch.seed_r2.decoy_collision_hits >= if scratch.r2_fwd.len() >= 60 { 2 } else { 1 }
            }
        });
    let decoy_r1 = if need_d1 {
        collect_decoy_seeds(idx, scratch.r1_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r1);
        extend_decoy_candidates_seeded(
            idx,
            raw_r1,
            &scratch.r1_fwd,
            &mut scratch.r1_rc,
            &mut r1_rc_ready,
            &scratch.seed_r1,
            r1_best_score,
            r1_best_hits,
            cfg,
            &mut scratch.ref_buf,
            &mut scratch.dp_h,
            &mut scratch.dp_prev_h,
            &mut scratch.dp_f,
            &mut scratch.dp_prev_f,
            &mut scratch.dp_tb,
            &mut r1_decoys,
        )
    } else {
        0
    };
    let decoy_r2 = if need_d2 {
        collect_decoy_seeds(idx, scratch.r2_fwd.len(), cfg.max_decoy_candidates, &mut scratch.seed_r2);
        extend_decoy_candidates_seeded(
            idx,
            raw_r2,
            &scratch.r2_fwd,
            &mut scratch.r2_rc,
            &mut r2_rc_ready,
            &scratch.seed_r2,
            r2_best_score,
            r2_best_hits,
            cfg,
            &mut scratch.ref_buf,
            &mut scratch.dp_h,
            &mut scratch.dp_prev_h,
            &mut scratch.dp_f,
            &mut scratch.dp_prev_f,
            &mut scratch.dp_tb,
            &mut r2_decoys,
        )
    } else {
        0
    };

    let r1_opt = if !r1_hits.is_empty() && decoy_r1 <= r1_hits[0].score {
        let s2 = r1_hits.get(1).map(|x| x.score).unwrap_or(0).max(decoy_r1);
        let bsc = r1_hits[0].score;
        let nt = r1_hits.iter().filter(|h| bsc - h.score <= 4).count() as u32
            + u32::from(decoy_r1 > 0 && bsc - decoy_r1 <= 4);
        let mut a = r1_hits.swap_remove(0);
        a.mapq = compute_mapq(a.score, s2, max_r1, nt);
        a.second_best_score = s2;
        a.decoy_best_score = decoy_r1;
        Some(a)
    } else {
        None
    };
    let r2_opt = if !r2_hits.is_empty() && decoy_r2 <= r2_hits[0].score {
        let s2 = r2_hits.get(1).map(|x| x.score).unwrap_or(0).max(decoy_r2);
        let bsc = r2_hits[0].score;
        let nt = r2_hits.iter().filter(|h| bsc - h.score <= 4).count() as u32
            + u32::from(decoy_r2 > 0 && bsc - decoy_r2 <= 4);
        let mut a = r2_hits.swap_remove(0);
        a.mapq = compute_mapq(a.score, s2, max_r2, nt);
        a.second_best_score = s2;
        a.decoy_best_score = decoy_r2;
        Some(a)
    } else {
        None
    };

    if r1_opt.is_some() || r2_opt.is_some() {
        PairedAlignOutcome::SingleMapped {
            r1: r1_opt,
            r2: r2_opt,
        }
    } else if decoy_r1 >= min_r1 || decoy_r2 >= min_r2 {
        PairedAlignOutcome::OffTargetDecoy
    } else {
        PairedAlignOutcome::Unmapped
    }
}
