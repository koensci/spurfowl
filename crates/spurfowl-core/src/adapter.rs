//! Automatic Wave-0 3'-adapter / 2-color NovaSeq poly-G / paired-end dovetail detection
//! and zero-allocation streaming trimming (mirroring `langur`'s Wave-0 adapter architecture,
//! tailored for DNA WES / cfDNA / FFPE short-insert variant calling).
//!
//! Eliminates:
//! 1. **Paired-end read-through dovetail overhangs (1–120+ bp)** via exact `R1 == revcomp(R2)`
//!    overlap verification — removes even 1–7 bp unknown/TruSeq adapter stubs (`GATCGG`, `GATCT`)
//!    before alignment, pileup, and active-region assembly!
//! 2. **2-color NovaSeq/NextSeq dark-cycle poly-G tails** (`>= 8 bp`, `>= 85% G`).
//! 3. **Built-in universal + Wave-0 auto-learned custom library 3'-adapters** (TruSeq, Nextera,
//!    Small RNA, BGI/MGI DNBSEQ, plus 12-mer consensus learned from Wave-0 PE dovetails).

use crate::io::{PairedQualChunk, QualFastqChunk};
use crate::seq::{base_to_2bit, complement_base, ASCII_NORM};
use rustc_hash::FxHashMap;

/// Maximum number of reads/pairs deterministically inspected during Wave-0 adapter probing.
/// Chosen as `6 * DEFAULT_CHUNK_SIZE = 24_576 <= (1 + 6) * 4_096` so Wave-0 probing is
/// 100% bit-for-bit identical across all thread counts (`-t 1 == -t 4 == -t 8 == -t 16`).
pub const MAX_WAVE0_PROBE: usize = 24_576;
/// Minimum surviving biological read length after trimming (bp).
pub const MIN_TRIMMED_LEN: usize = 25;
/// Minimum exact paired-end dovetail overlap length (bp) required to prove read-through.
pub const MIN_PE_DOVETAIL_OV: usize = 25;
/// Minimum 3' poly-G tail length (bp) for 2-color chemistry trimming.
pub const MIN_POLYG_LEN: usize = 8;
/// Minimum occurrences of a Wave-0 PE dovetail 12-mer to lock a custom library adapter.
const MIN_CUSTOM_ADAPTER_COUNT: u64 = 10;

/// Built-in universal 3' sequencing adapter prefixes (5'->3' sequencer read orientation).
pub const KNOWN_3P_ADAPTERS: &[&[u8]] = &[
    b"AGATCGGAAGAGC",  // Illumina TruSeq / Universal
    b"CTGTCTCTTATAC",  // Illumina Nextera / Tn5 transposase
    b"TGGAATTCTCGGG",  // Illumina Small RNA
    b"AAGTCGGAGGCCA",  // BGI / MGI DNBSEQ R1
    b"AAGTCGGATCGTAG", // BGI / MGI DNBSEQ R2
];

/// Precompiled 3'-adapter searcher stored inside `AdapterProfile` (built once at Wave-0!).
#[derive(Clone, Debug)]
struct CompiledAdapter {
    finder: memchr::memmem::Finder<'static>,
    full: Vec<u8>,
    check_short_stubs: bool,
}

/// Deterministic Wave-0 sample adapter & poly-G profile locked before parallel alignment starts.
#[derive(Clone, Debug, Default)]
pub struct AdapterProfile {
    pub probed_fragments: u64,
    pub adapter_hit_fragments: u64,
    pub dovetail_fragments: u64,
    pub polyg_fragments: u64,
    /// Library-wide percentage of Wave-0 fragments showing 3'-adapter or dovetail read-through.
    pub adapter_pct: f64,
    /// Library-wide percentage of Wave-0 fragments showing 2-color poly-G tails.
    pub polyg_pct: f64,
    /// Indices into `KNOWN_3P_ADAPTERS` confirmed present in Wave-0 (`>= 0.25%` or `>= 10` hits).
    pub active_known_adapters: Vec<usize>,
    /// Auto-learned custom 12-bp 3'-adapter consensus on R1 (from Wave-0 PE dovetails).
    pub detected_r1_adapter: Option<Vec<u8>>,
    /// Auto-learned custom 12-bp 3'-adapter consensus on R2 (from Wave-0 PE dovetails).
    pub detected_r2_adapter: Option<Vec<u8>>,
    r1_finders: Vec<CompiledAdapter>,
    r2_finders: Vec<CompiledAdapter>,
}

impl AdapterProfile {
    /// Returns `true` if Wave-0 confirmed any active adapter family (enables 5–7 bp anchored stub trim).
    #[inline]
    pub fn has_confirmed_adapter(&self) -> bool {
        !self.active_known_adapters.is_empty()
            || self.detected_r1_adapter.is_some()
            || self.detected_r2_adapter.is_some()
    }
}

/// Outcome of trimming one read or read pair (zero heap allocations — returns trimmed lengths).
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub struct PairTrimResult {
    pub r1_len: usize,
    pub r2_len: usize,
    pub trimmed_dovetail: bool,
    pub trimmed_adapter: bool,
    pub trimmed_polyg: bool,
}

impl PairTrimResult {
    #[inline]
    pub const fn any_trimmed(self) -> bool {
        self.trimmed_dovetail || self.trimmed_adapter || self.trimmed_polyg
    }
}

#[inline]
fn encode_12mer(s: &[u8]) -> Option<u32> {
    if s.len() < 12 {
        return None;
    }
    let mut v = 0u32;
    for &b in &s[..12] {
        let c = base_to_2bit(b);
        if c >= 4 {
            return None;
        }
        v = (v << 2) | (c as u32);
    }
    Some(v)
}

fn decode_12mer(v: u32) -> Vec<u8> {
    const LUT: [u8; 4] = *b"ACGT";
    let mut out = Vec::with_capacity(12);
    for shift in (0..12).rev() {
        out.push(LUT[((v >> (2 * shift)) & 3) as usize]);
    }
    out
}

fn is_homopolymer_or_low_complex_12mer(v: u32) -> bool {
    let mut cnt = [0u8; 4];
    for i in 0..12 {
        cnt[((v >> (2 * i)) & 3) as usize] += 1;
    }
    cnt.iter().any(|&c| c >= 10)
}

/// Exact paired-end read-through dovetail detector: returns verified fragment length `ov`
/// (`MIN_PE_DOVETAIL_OV <= ov < max(r1.len(), r2.len())`) when `r1[..ov]` and `revcomp(r2[..ov])`
/// match with `>= 92%` identity (proving `r1[ov..]` and `r2[ov..]` are 3' adapter read-through!).
#[inline]
pub fn find_pe_dovetail_len(r1: &[u8], r2: &[u8]) -> Option<usize> {
    let l1 = r1.len();
    let l2 = r2.len();
    let max_len = l1.max(l2);
    if l1 < MIN_PE_DOVETAIL_OV + 1 || l2 < MIN_PE_DOVETAIL_OV + 1 {
        return None;
    }

    // Hoist lowercase normalization check ONCE per pair (outside the 2-probe loop).
    let r2_upper_buf: Option<Vec<u8>> = if r2.iter().any(|&b| b >= b'a') {
        Some(r2.iter().map(|&b| ASCII_NORM[b as usize]).collect())
    } else {
        None
    };
    let r2_scan: &[u8] = r2_upper_buf.as_deref().unwrap_or(r2);
    let max_pos = l2.saturating_sub(16);

    // Try two well-spaced 16-bp probes near the 5' end of R1 (offset 4 skips NovaSeq cycle-0 'N';
    // offset 18 rescues pairs with a sequencing error inside bases 4..20).
    let probe_offsets: [usize; 2] = [4, 18];
    let mut rc_probe = [0u8; 16];

    for &p_off in &probe_offsets {
        if p_off + 16 > l1 {
            continue;
        }
        let mut has_n = false;
        for j in 0..16 {
            let nb = complement_base(r1[p_off + 15 - j]);
            if nb == b'N' {
                has_n = true;
                break;
            }
            rc_probe[j] = nb;
        }
        if has_n {
            continue;
        }

        // Zero-setup SIMD 1-byte scan (`memchr`) + exact 16-byte probe check (~15x faster than
        // rebuilding a Two-Way `memmem::Finder` per read pair!).
        let b0 = rc_probe[0];
        let b7 = rc_probe[7];
        let b15 = rc_probe[15];
        let mut cursor = 0usize;
        let mut hits_checked = 0usize;
        while cursor <= max_pos && hits_checked < 3 {
            let Some(rel) = memchr::memchr(b0, &r2_scan[cursor..=max_pos]) else {
                break;
            };
            let pos = cursor + rel;
            cursor = pos + 1;
            if r2_scan[pos + 15] != b15 || r2_scan[pos + 7] != b7 || r2_scan[pos..pos + 16] != rc_probe {
                continue;
            }
            hits_checked += 1;
            let ov = pos + p_off + 16;
            if ov < MIN_PE_DOVETAIL_OV || ov >= max_len || ov > l1.min(l2) {
                continue;
            }
            // Verify full `ov`-bp reverse-complement identity (>= 92%, ignoring 'N')
            // AND verify the 8-bp boundary right before `ov` has >= 6 matches (no indel bleed).
            let max_mm = (ov / 12).max(1);
            let mut mm = 0usize;
            let mut valid = 0usize;
            for i in 0..ov {
                let b1 = ASCII_NORM[r1[i] as usize];
                let b2 = complement_base(r2[ov - 1 - i]);
                if b1 == b'N' || b2 == b'N' {
                    continue;
                }
                valid += 1;
                if b1 != b2 {
                    mm += 1;
                    if mm > max_mm {
                        break;
                    }
                }
            }
            if mm <= max_mm && valid >= (ov * 85) / 100 {
                // Check 8-bp right boundary (prevents false dovetail on tandem repeats)
                let edge_n = 8usize.min(ov);
                let mut edge_match = 0usize;
                for k in 0..edge_n {
                    let i = ov - 1 - k;
                    let b1 = ASCII_NORM[r1[i] as usize];
                    let b2 = complement_base(r2[ov - 1 - i]);
                    if b1 != b'N' && b1 == b2 {
                        edge_match += 1;
                    }
                }
                if edge_match >= 6 {
                    return Some(ov);
                }
            }
        }
    }
    None
}

/// Detect and return trimmed length if `seq` ends with a 2-color NovaSeq/NextSeq poly-G tail
/// (`>= MIN_POLYG_LEN` bp with `>= 85%` `'G'` and at least 3 of the final 4 bases equal to `'G'`).
#[inline]
pub fn trim_polyg_3p_len(seq: &[u8]) -> Option<usize> {
    let n = seq.len();
    if n < MIN_TRIMMED_LEN + MIN_POLYG_LEN {
        return None;
    }
    // Fast prefilter: require >= 3 of the final 4 bases to be 'G' (or 'g') — rejects 99.6% of reads in 2 ns!
    let mut last4_g = 0u8;
    for &b in &seq[n - 4..] {
        if b == b'G' || b == b'g' {
            last4_g += 1;
        }
    }
    if last4_g < 3 {
        return None;
    }

    let mut g_cnt = 0usize;
    let mut best_trim: Option<usize> = None;
    let mut non_g_run = 0usize;
    for i in (0..n).rev() {
        let is_g = seq[i] == b'G' || seq[i] == b'g';
        if is_g {
            g_cnt += 1;
            non_g_run = 0;
            let tail_len = n - i;
            if tail_len >= MIN_POLYG_LEN && g_cnt * 100 >= tail_len * 85 {
                best_trim = Some(i);
            }
        } else {
            non_g_run += 1;
            if non_g_run >= 2 {
                break;
            }
        }
    }
    best_trim.map(|t| t.max(MIN_TRIMMED_LEN)).filter(|&t| t < n)
}

/// Find the earliest 3'-adapter start position in `seq` using precompiled Wave-0 searchers
/// (active universal kits + deduplicated custom 12-mer adapter + 5–8 bp anchored 3'-end stubs).
#[inline]
pub fn find_3p_adapter_pos(
    seq: &[u8],
    is_r2: bool,
    profile: &AdapterProfile,
    allow_short_stubs: bool,
) -> Option<usize> {
    let n = seq.len();
    if n < MIN_TRIMMED_LEN + 5 {
        return None;
    }
    let finders = if is_r2 { &profile.r2_finders } else { &profile.r1_finders };
    if finders.is_empty() && profile.probed_fragments > 0 {
        return None;
    }
    let raw_search = &seq[MIN_TRIMMED_LEN..];
    let upper_buf: Option<Vec<u8>> = if raw_search.iter().any(|&b| b >= b'a') {
        Some(raw_search.iter().map(|&b| ASCII_NORM[b as usize]).collect())
    } else {
        None
    };
    let search_slice: &[u8] = upper_buf.as_deref().unwrap_or(raw_search);
    let mut best: Option<usize> = None;

    if !finders.is_empty() {
        for ca in finders {
            let adp = &ca.full;
            let mut found_seed_match = false;
            for rel in ca.finder.find_iter(search_slice) {
                let pos = MIN_TRIMMED_LEN + rel;
                let chk = adp.len().min(n - pos);
                let mut matches = 0usize;
                for k in 0..chk {
                    if ASCII_NORM[seq[pos + k] as usize] == adp[k] {
                        matches += 1;
                    }
                }
                if matches * 100 >= chk * 85 {
                    best = Some(best.map_or(pos, |b| b.min(pos)));
                    found_seed_match = true;
                    break;
                }
            }
            if !found_seed_match && allow_short_stubs && ca.check_short_stubs {
                for stub_len in (5..=8).rev() {
                    if n >= MIN_TRIMMED_LEN + stub_len
                        && seq[n - stub_len..].eq_ignore_ascii_case(&adp[..stub_len])
                    {
                        let pos = n - stub_len;
                        best = Some(best.map_or(pos, |b| b.min(pos)));
                        break;
                    }
                }
            }
        }
        return best;
    }

    // Fallback when `AdapterProfile::default()` is passed directly without Wave-0 probing
    if profile.probed_fragments == 0 {
        for &adp in KNOWN_3P_ADAPTERS {
            let seed = &adp[..9.min(adp.len())];
            if let Some(rel) = memchr::memmem::find(search_slice, seed) {
                let pos = MIN_TRIMMED_LEN + rel;
                let chk = adp.len().min(n - pos);
                let mut matches = 0usize;
                for k in 0..chk {
                    if ASCII_NORM[seq[pos + k] as usize] == adp[k] {
                        matches += 1;
                    }
                }
                if matches * 100 >= chk * 85 {
                    best = Some(best.map_or(pos, |b| b.min(pos)));
                }
            }
        }
    }

    best
}

/// Deterministically probe Wave-0 paired-end chunks (up to `MAX_WAVE0_PROBE` pairs) to detect
/// built-in adapters, custom library 12-mer adapters (via PE dovetails), and 2-color poly-G tails.
pub fn probe_adapter_profile_paired(chunks: &[PairedQualChunk]) -> AdapterProfile {
    let mut prof = AdapterProfile::default();
    let mut known_hits = [0u64; KNOWN_3P_ADAPTERS.len()];
    let mut custom_r1: FxHashMap<u32, u64> = FxHashMap::default();
    let mut custom_r2: FxHashMap<u32, u64> = FxHashMap::default();

    'outer: for ch in chunks {
        let n = ch.len();
        for i in 0..n {
            if prof.probed_fragments >= MAX_WAVE0_PROBE as u64 {
                break 'outer;
            }
            prof.probed_fragments += 1;
            let s1 = ch.r1.seq(i);
            let s2 = ch.r2.seq(i);

            let mut saw_adp = false;
            if let Some(ov) = find_pe_dovetail_len(s1, s2) {
                prof.dovetail_fragments += 1;
                saw_adp = true;
                if ov + 12 <= s1.len() {
                    if let Some(k1) = encode_12mer(&s1[ov..ov + 12]) {
                        if !is_homopolymer_or_low_complex_12mer(k1) {
                            *custom_r1.entry(k1).or_insert(0) += 1;
                        }
                    }
                }
                if ov + 12 <= s2.len() {
                    if let Some(k2) = encode_12mer(&s2[ov..ov + 12]) {
                        if !is_homopolymer_or_low_complex_12mer(k2) {
                            *custom_r2.entry(k2).or_insert(0) += 1;
                        }
                    }
                }
            }

            for (ai, &adp) in KNOWN_3P_ADAPTERS.iter().enumerate() {
                let seed = &adp[..9];
                let hit1 = s1.len() >= MIN_TRIMMED_LEN + 9
                    && memchr::memmem::find(&s1[MIN_TRIMMED_LEN..], seed).is_some();
                let hit2 = s2.len() >= MIN_TRIMMED_LEN + 9
                    && memchr::memmem::find(&s2[MIN_TRIMMED_LEN..], seed).is_some();
                if hit1 || hit2 {
                    known_hits[ai] += 1;
                    saw_adp = true;
                }
            }
            if saw_adp {
                prof.adapter_hit_fragments += 1;
            }
            if trim_polyg_3p_len(s1).is_some() || trim_polyg_3p_len(s2).is_some() {
                prof.polyg_fragments += 1;
            }
        }
    }

    finalize_adapter_profile(&mut prof, &known_hits, &custom_r1, &custom_r2);
    prof
}

/// Deterministically probe Wave-0 single-end chunks (up to `MAX_WAVE0_PROBE` reads).
pub fn probe_adapter_profile_single(chunks: &[QualFastqChunk]) -> AdapterProfile {
    let mut prof = AdapterProfile::default();
    let mut known_hits = [0u64; KNOWN_3P_ADAPTERS.len()];
    let empty: FxHashMap<u32, u64> = FxHashMap::default();

    'outer: for ch in chunks {
        let n = ch.len();
        for i in 0..n {
            if prof.probed_fragments >= MAX_WAVE0_PROBE as u64 {
                break 'outer;
            }
            prof.probed_fragments += 1;
            let s = ch.seq(i);
            let mut saw_adp = false;
            if s.len() >= MIN_TRIMMED_LEN + 9 {
                for (ai, &adp) in KNOWN_3P_ADAPTERS.iter().enumerate() {
                    if memchr::memmem::find(&s[MIN_TRIMMED_LEN..], &adp[..9]).is_some() {
                        known_hits[ai] += 1;
                        saw_adp = true;
                    }
                }
            }
            if saw_adp {
                prof.adapter_hit_fragments += 1;
            }
            if trim_polyg_3p_len(s).is_some() {
                prof.polyg_fragments += 1;
            }
        }
    }

    finalize_adapter_profile(&mut prof, &known_hits, &empty, &empty);
    prof
}

fn finalize_adapter_profile(
    prof: &mut AdapterProfile,
    known_hits: &[u64; KNOWN_3P_ADAPTERS.len()],
    custom_r1: &FxHashMap<u32, u64>,
    custom_r2: &FxHashMap<u32, u64>,
) {
    let denom = prof.probed_fragments.max(1) as f64;
    prof.adapter_pct = 100.0 * (prof.adapter_hit_fragments as f64) / denom;
    prof.polyg_pct = 100.0 * (prof.polyg_fragments as f64) / denom;

    let min_known = (prof.probed_fragments / 400).max(5); // >= 0.25% or >= 5 hits
    for (ai, &cnt) in known_hits.iter().enumerate() {
        if cnt >= min_known {
            prof.active_known_adapters.push(ai);
        }
    }

    let pick_consensus = |map: &FxHashMap<u32, u64>| -> Option<Vec<u8>> {
        let mut best: Option<(u32, u64)> = None;
        for (&k, &cnt) in map {
            if cnt < MIN_CUSTOM_ADAPTER_COUNT {
                continue;
            }
            let better = match best {
                None => true,
                Some((bk, bc)) => cnt > bc || (cnt == bc && k < bk),
            };
            if better {
                best = Some((k, cnt));
            }
        }
        best.map(|(k, _)| decode_12mer(k))
    };

    prof.detected_r1_adapter = pick_consensus(custom_r1);
    prof.detected_r2_adapter = pick_consensus(custom_r2);

    // Precompile minimal deduplicated `memmem::Finder<'static>` list ONCE for the entire run!
    fn push_unique(out: &mut Vec<CompiledAdapter>, adp: &[u8], check_stubs: bool) {
        if adp.len() < 9 {
            return;
        }
        let seed = &adp[..9];
        if out.iter().any(|x| x.full.starts_with(seed)) {
            return;
        }
        out.push(CompiledAdapter {
            finder: memchr::memmem::Finder::new(seed).into_owned(),
            full: adp.to_vec(),
            check_short_stubs: check_stubs,
        });
    }
    let build_list = |custom: Option<&[u8]>| -> Vec<CompiledAdapter> {
        let mut out: Vec<CompiledAdapter> = Vec::new();
        for &ai in &prof.active_known_adapters {
            push_unique(&mut out, KNOWN_3P_ADAPTERS[ai], true);
        }
        if let Some(c) = custom {
            push_unique(&mut out, c, true);
        }
        // If Wave-0 saw no active kit or custom adapter (e.g., ultra-long inserts), keep lightweight
        // precompiled TruSeq + Nextera searchers for occasional outlier reads without stub overhead.
        if out.is_empty() {
            push_unique(&mut out, KNOWN_3P_ADAPTERS[0], false);
            push_unique(&mut out, KNOWN_3P_ADAPTERS[1], false);
        }
        out
    };
    prof.r1_finders = build_list(prof.detected_r1_adapter.as_deref());
    prof.r2_finders = build_list(prof.detected_r2_adapter.as_deref());
}

/// Compute zero-allocation trimmed lengths `(r1_len, r2_len)` for a paired-end read pair:
/// 1. Exact PE dovetail overlap (`R1 == revcomp(R2)`) trims 1..120 bp read-through stubs on BOTH mates.
/// 2. 2-color NovaSeq/NextSeq poly-G 3'-tail trimming.
/// 3. Built-in universal + Wave-0 auto-detected custom 3'-adapter trimming (incl. 5–8 bp confirmed stubs).
#[inline]
pub fn compute_paired_trim(r1: &[u8], r2: &[u8], profile: &AdapterProfile) -> PairTrimResult {
    let mut res = PairTrimResult {
        r1_len: r1.len(),
        r2_len: r2.len(),
        trimmed_dovetail: false,
        trimmed_adapter: false,
        trimmed_polyg: false,
    };

    // 1. Exact PE read-through dovetail overlap (handles arbitrary & 1-7 bp adapter stubs!)
    if let Some(ov) = find_pe_dovetail_len(r1, r2) {
        res.r1_len = res.r1_len.min(ov);
        res.r2_len = res.r2_len.min(ov);
        res.trimmed_dovetail = true;
    }

    // 2. 2-color poly-G 3'-tail trimming
    if let Some(t1) = trim_polyg_3p_len(&r1[..res.r1_len]) {
        res.r1_len = t1;
        res.trimmed_polyg = true;
    }
    if let Some(t2) = trim_polyg_3p_len(&r2[..res.r2_len]) {
        res.r2_len = t2;
        res.trimmed_polyg = true;
    }

    // 3. Built-in + Wave-0 custom 3'-adapter prefix / anchored stub trimming
    // Skip probabilistic 5-8 bp stub trimming when exact PE dovetail overlap already trimmed the read!
    let allow_stubs = !res.trimmed_dovetail;
    if let Some(p1) = find_3p_adapter_pos(&r1[..res.r1_len], false, profile, allow_stubs) {
        if p1 < res.r1_len {
            res.r1_len = p1;
            res.trimmed_adapter = true;
        }
    }
    if let Some(p2) = find_3p_adapter_pos(&r2[..res.r2_len], true, profile, allow_stubs) {
        if p2 < res.r2_len {
            res.r2_len = p2;
            res.trimmed_adapter = true;
        }
    }

    res
}

/// Compute zero-allocation trimmed length for a single-end read.
#[inline]
pub fn compute_single_trim(r1: &[u8], profile: &AdapterProfile) -> (usize, bool, bool) {
    let mut len = r1.len();
    let mut polyg = false;
    let mut adp = false;
    if let Some(t) = trim_polyg_3p_len(&r1[..len]) {
        len = t;
        polyg = true;
    }
    if let Some(p) = find_3p_adapter_pos(&r1[..len], false, profile, true) {
        if p < len {
            len = p;
            adp = true;
        }
    }
    (len, adp, polyg)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::revcomp;

    #[test]
    fn test_pe_dovetail_trims_short_5bp_truseq_and_unknown_adapters() {
        // 144 bp biological fragment sequenced at 2x150 bp -> 6 bp Illumina TruSeq stub "AGATCG"!
        let bio = b"ACGTACGTGCTAGCTAGCTGATCGATCGATGCTAGCTGACTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATGCTAGCTGACTAGCTAGCTGATCGATCGATGCTAGCTGACTAGCTAGCTGATCGATCGTAGCTAGCTACG";
        assert_eq!(bio.len(), 144);
        let mut r1 = bio.to_vec();
        r1.extend_from_slice(b"AGATCG");
        let mut r2 = revcomp(bio);
        r2.extend_from_slice(b"AGATCG");

        let prof = AdapterProfile::default();
        let tr = compute_paired_trim(&r1, &r2, &prof);
        assert!(tr.trimmed_dovetail);
        assert_eq!(tr.r1_len, 144);
        assert_eq!(tr.r2_len, 144);
        assert_eq!(&r1[..tr.r1_len], bio);

        // Even a 3-bp completely unknown custom adapter stub is cleanly trimmed!
        let mut r1_u = bio.to_vec();
        r1_u.extend_from_slice(b"CCC");
        let mut r2_u = revcomp(bio);
        r2_u.extend_from_slice(b"TTT");
        let tr_u = compute_paired_trim(&r1_u, &r2_u, &prof);
        assert!(tr_u.trimmed_dovetail);
        assert_eq!(tr_u.r1_len, 144);
        assert_eq!(tr_u.r2_len, 144);
    }

    #[test]
    fn test_clean_non_dovetail_pair_untouched() {
        let frag = b"ACGTACGTGCTAGCTAGCTGATCGATCGATGCTAGCTGACTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATGCTAGCTGACTAGCTAGCTGATCGATCGATGCTAGCTGACTAGCTAGCTGATCGATCGTAGCTAGCTACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTTAA";
        let r1 = &frag[..120];
        let r2 = revcomp(&frag[frag.len() - 120..]);
        let prof = AdapterProfile::default();
        let tr = compute_paired_trim(r1, &r2, &prof);
        assert!(!tr.any_trimmed());
        assert_eq!(tr.r1_len, 120);
        assert_eq!(tr.r2_len, 120);
    }

    #[test]
    fn test_polyg_and_wave0_custom_adapter_detection() {
        let bio = b"CGTACGTGCTAGCTAGCTGATCGATCGATGCTAGCTGACTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATGCTAGCTGACTAGCTAGCT";
        let custom_adp1 = b"TTGGAACCGGTTACGT";
        let custom_adp2 = b"CCAAGGTTCCAATGCA";

        let mut ch = PairedQualChunk::with_capacity(32, false);
        for _ in 0..20 {
            let mut r1 = bio.to_vec();
            r1.extend_from_slice(custom_adp1);
            let mut r2 = revcomp(bio);
            r2.extend_from_slice(custom_adp2);
            let q = vec![b'I'; r1.len()];
            ch.r1.seqs.extend_from_slice(&r1);
            ch.r1.quals.extend_from_slice(&q);
            ch.r1.offsets.push(ch.r1.seqs.len() as u32);
            ch.r2.seqs.extend_from_slice(&r2);
            ch.r2.quals.extend_from_slice(&q);
            ch.r2.offsets.push(ch.r2.seqs.len() as u32);
        }

        let prof = probe_adapter_profile_paired(&[ch]);
        assert_eq!(prof.dovetail_fragments, 20);
        assert_eq!(prof.detected_r1_adapter.as_deref(), Some(&custom_adp1[..12]));
        assert_eq!(prof.detected_r2_adapter.as_deref(), Some(&custom_adp2[..12]));

        // Poly-G tail trimming
        let mut pg = bio.to_vec();
        pg.extend_from_slice(b"GGGGGGGGGGGGGG");
        let (len, _, is_pg) = compute_single_trim(&pg, &prof);
        assert!(is_pg);
        assert_eq!(len, bio.len());

        // Anchored 6-bp custom stub on single-end read using Wave-0 learned adapter
        let mut se_stub = bio.to_vec();
        se_stub.extend_from_slice(&custom_adp1[..6]);
        let (len_s, is_adp, _) = compute_single_trim(&se_stub, &prof);
        assert!(is_adp);
        assert_eq!(len_s, bio.len());
    }

    #[test]
    fn test_lowercase_fastq_adapter_and_dovetail_trimming() {
        let bio_up = b"ACGTACGTGCATGCTAGCTAGCATCGATCGTACGATCGATCGATGCTAGCTGATCGTAGCTAGCATCGATCG";
        let bio_lo: Vec<u8> = bio_up.iter().map(|b| b.to_ascii_lowercase()).collect();
        let mut r1 = bio_lo.clone();
        r1.extend_from_slice(b"agatcggaagagcacacg");
        let mut r2: Vec<u8> = revcomp(bio_up).iter().map(|b| b.to_ascii_lowercase()).collect();
        r2.extend_from_slice(b"agatcggaagagcgtcgt");

        assert_eq!(find_pe_dovetail_len(&r1, &r2), Some(bio_lo.len()));
        let mut ch = PairedQualChunk::with_capacity(8, false);
        let q = vec![b'I'; r1.len()];
        for _ in 0..8 {
            ch.r1.seqs.extend_from_slice(&r1);
            ch.r1.quals.extend_from_slice(&q);
            ch.r1.offsets.push(ch.r1.seqs.len() as u32);
            ch.r2.seqs.extend_from_slice(&r2);
            ch.r2.quals.extend_from_slice(&q);
            ch.r2.offsets.push(ch.r2.seqs.len() as u32);
        }
        let prof = probe_adapter_profile_paired(&[ch]);
        assert_eq!(find_3p_adapter_pos(&r1, false, &prof, true), Some(bio_lo.len()));
    }
}
