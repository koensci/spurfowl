//! Allele-specific WES Copy Number (CNV), cnLOH, focal amplifications & homozygous deletions
//! (*CDKN2A*, *PTEN*, *BRCA2*, *EGFR*, *ERBB2*, *MYC*, etc.), and joint Tumor Purity & Ploidy
//! estimation.
//!
//! Phase 3 upgrades:
//! 1. **GC-content + target-length normalization** + outlier-clipped PoN PCA projection (`[-1, 1]`).
//! 2. **Iterative Purity-Aware 7-State Viterbi HMM** (`HomDel`, `HemDel`, `Neutral`, `cnLOH`,
//!    `Gain_2_1`, `BalGain_2_2`, `Amp_High`): Pass 1 detects altered segments -> grid-search
//!    `(purity, ploidy)` -> Pass 2 re-segments using purity-adjusted `log2R(α, ψ)` and `BAF(α)`
//!    so 30–60%-purity deletions & cnLOH are accurately recovered!
//! 3. **Overdispersed Beta-Binomial BAF emission (`rho = 0.03`)**: prevents deep 300× SNPs from
//!    overpowering `log2R` log-likelihoods.
//! 4. **Matched-Normal Confirmed Het-SNP Injection** in paired mode: retains high-purity LOH sites
//!    (`tumor_af < 0.05` or `> 0.95`) confirmed heterozygous in Normal, while excluding `.sann`
//!    `HlaMhc` / `SegDupParalog` masked regions!
//! 5. **Per-target `.cnv.tsv.gz`**, `.cnv.segments.tsv`, and `.cnv.focal.tsv` outputs with
//!    single-exon capture-dropout protection on tumor-only `Focal_HomDel`.

use crate::error::Result;
use crate::index::MmapIndex;
use crate::pileup::{unpack_alt_key, unpack_genomic_key, ProfileResult};
use crate::sann::{MaskedRegionKind, MmapAnn, SannBinding};
use crate::variants::ln_binom;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use genomics_core::stats::{ln_gamma, regularized_gamma_p};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CnvState {
    HomDel = 0,
    HemDel = 1,
    Neutral = 2,
    CnLoh = 3,
    Gain21 = 4,
    BalGain22 = 5,
    AmpHigh = 6,
}

impl CnvState {
    pub const ALL: [Self; 7] = [
        Self::HomDel,
        Self::HemDel,
        Self::Neutral,
        Self::CnLoh,
        Self::Gain21,
        Self::BalGain22,
        Self::AmpHigh,
    ];

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::HomDel => "HomDel",
            Self::HemDel => "HemDel",
            Self::Neutral => "Neutral",
            Self::CnLoh => "cnLOH",
            Self::Gain21 => "Gain_2_1",
            Self::BalGain22 => "BalGain_2_2",
            Self::AmpHigh => "Amp_High",
        }
    }

    pub const fn total_cn(self) -> (u8, u8) {
        match self {
            Self::HomDel => (0, 0),
            Self::HemDel => (1, 0),
            Self::Neutral => (1, 1),
            Self::CnLoh => (2, 0),
            Self::Gain21 => (2, 1),
            Self::BalGain22 => (2, 2),
            Self::AmpHigh => (5, 1),
        }
    }

    /// Purity- and ploidy-adjusted expected `log2R` for state `(maj, min)`.
    #[inline]
    pub fn expected_log2r_for(self, purity: f64, ploidy: f64) -> f64 {
        let (maj, min) = self.total_cn();
        let cn = (maj + min) as f64;
        let denom = (purity * ploidy + (1.0 - purity) * 2.0).max(0.2);
        let num = (purity * cn + (1.0 - purity) * 2.0).max(0.05);
        (num / denom).log2()
    }

    /// Purity-adjusted expected folded major-allele BAF `mu in [0.50, 0.99]`.
    #[inline]
    pub fn expected_baf_mu_for(self, purity: f64) -> f64 {
        let (maj, min) = self.total_cn();
        let cn = (maj + min) as f64;
        let num = purity * (maj as f64) + (1.0 - purity);
        let den = (purity * cn + (1.0 - purity) * 2.0).max(0.1);
        let raw = num / den;
        raw.max(1.0 - raw).clamp(0.50, 0.99)
    }
}

/// Overdispersed Beta-Binomial log-PMF `ln P(k | n, mu, rho)` (`M = (1 - rho) / rho`).
#[inline]
pub fn ln_betabinom_pmf(n: u32, k: u32, mu: f64, rho: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    let p = mu.clamp(1e-4, 1.0 - 1e-4);
    let r = rho.clamp(1e-4, 0.5);
    let m = ((1.0 - r) / r).max(1.0);
    let a = p * m;
    let b = (1.0 - p) * m;
    let nf = n as f64;
    let kf = k as f64;
    ln_binom(n, k)
        + ln_gamma(kf + a)
        + ln_gamma(nf - kf + b)
        - ln_gamma(nf + a + b)
        + ln_gamma(a + b)
        - ln_gamma(a)
        - ln_gamma(b)
}

/// Panel-of-Normals target-depth baseline (supports single matched normal OR multi-sample PCA PoN).
#[derive(Clone, Debug)]
pub struct CnvPonBaseline {
    /// Median normalized log2 depth per target (`len == idx.targets().len()`).
    pub target_median_log2: Vec<f64>,
    /// Orthonormal top-K principal components of PoN target-depth variation (`K x num_targets`).
    pub pca_components: Vec<Vec<f64>>,
    /// True if built from a matched normal or PoN with confirmed capture coverage.
    pub has_reference_baseline: bool,
}

impl CnvPonBaseline {
    /// Build a PoN baseline from a matched-normal target depth profile.
    pub fn from_matched_normal(idx: &MmapIndex, normal_profile: &ProfileResult) -> Self {
        let norm_log2 = gc_and_length_normalized_log2_depth(idx, normal_profile);
        Self {
            target_median_log2: norm_log2,
            pca_components: Vec::new(),
            has_reference_baseline: true,
        }
    }

    /// Build a multi-normal PCA-denoised PoN baseline from a matrix of normal samples (`samples x targets`).
    pub fn from_normal_matrix(sample_log2_rows: &[Vec<f64>], max_pcs: usize) -> Option<Self> {
        let n_samples = sample_log2_rows.len();
        if n_samples == 0 {
            return None;
        }
        let n_targets = sample_log2_rows[0].len();
        if n_targets == 0 || sample_log2_rows.iter().any(|r| r.len() != n_targets) {
            return None;
        }

        // Per-target median across normals
        let mut medians = vec![0.0f64; n_targets];
        let mut col = Vec::with_capacity(n_samples);
        for (t, med_slot) in medians.iter_mut().enumerate().take(n_targets) {
            col.clear();
            for row in sample_log2_rows {
                if let Some(&v) = row.get(t) {
                    if v.is_finite() {
                        col.push(v);
                    }
                }
            }
            *med_slot = median_f64(&mut col);
        }

        // Centered residual matrix R (n_samples x n_targets) -> top-K right singular vectors
        let k = max_pcs.min(n_samples.saturating_sub(1)).min(5);
        let mut resid: Vec<Vec<f64>> = sample_log2_rows
            .iter()
            .map(|r| {
                r.iter()
                    .enumerate()
                    .map(|(t, &v)| if v.is_finite() { v - medians[t] } else { 0.0 })
                    .collect()
            })
            .collect();

        let mut pcs: Vec<Vec<f64>> = Vec::with_capacity(k);
        for pc_i in 0..k {
            let mut v = vec![0.0f64; n_targets];
            for (t, slot) in v.iter_mut().enumerate() {
                *slot = (((t.wrapping_mul(31) + pc_i * 17 + 1) % 97) as f64 / 97.0) - 0.5;
            }
            normalize_vec(&mut v);
            let mut converged_nonzero = false;
            for _ in 0..12 {
                let mut u = vec![0.0f64; n_samples];
                for (si, row) in resid.iter().enumerate() {
                    let mut dot = 0.0;
                    for t in 0..n_targets {
                        dot += row[t] * v[t];
                    }
                    u[si] = dot;
                }
                let mut v_next = vec![0.0f64; n_targets];
                for (si, row) in resid.iter().enumerate() {
                    let ui = u[si];
                    for t in 0..n_targets {
                        v_next[t] += row[t] * ui;
                    }
                }
                for prev in &pcs {
                    let dot: f64 = v_next.iter().zip(prev).map(|(a, b)| a * b).sum();
                    for t in 0..n_targets {
                        v_next[t] -= dot * prev[t];
                    }
                }
                if normalize_vec(&mut v_next) < 1e-9 {
                    converged_nonzero = false;
                    break;
                }
                v = v_next;
                converged_nonzero = true;
            }
            if !converged_nonzero {
                break;
            }
            for row in &mut resid {
                let proj: f64 = row.iter().zip(&v).map(|(a, b)| a * b).sum();
                for t in 0..n_targets {
                    row[t] -= proj * v[t];
                }
            }
            pcs.push(v);
        }

        Some(Self {
            target_median_log2: medians,
            pca_components: pcs,
            has_reference_baseline: true,
        })
    }

    /// Load a `cohort_cnv_pon.tsv` (plain or `.gz`) written by `spurfowl cohort-qc`.
    /// Safely handles leading `#` comment lines before the header!
    pub fn from_tsv(path: &Path, expected_targets: usize) -> Result<Self> {
        let mut f = File::open(path)?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        let is_gz = n >= 2 && magic == [0x1f, 0x8b];
        let f2 = File::open(path)?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(f2)))
        } else {
            Box::new(BufReader::new(f2))
        };

        let mut rows: Vec<Vec<f64>> = Vec::new();
        let mut header_parsed = false;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if !header_parsed && cols.first().is_some_and(|c| *c == "Target_ID") {
                let n_samples = cols.len().saturating_sub(4);
                rows = vec![vec![f64::NAN; expected_targets]; n_samples];
                header_parsed = true;
                continue;
            }
            header_parsed = true;
            if cols.len() >= 5 {
                if rows.is_empty() {
                    let n_samples = cols.len().saturating_sub(4);
                    rows = vec![vec![f64::NAN; expected_targets]; n_samples];
                }
                let tid: usize = match cols[0].parse() {
                    Ok(v) if v < expected_targets => v,
                    _ => continue,
                };
                for (si, &val_s) in cols[4..].iter().enumerate() {
                    if let Some(row) = rows.get_mut(si) {
                        row[tid] = val_s.parse().unwrap_or(f64::NAN);
                    }
                }
            }
        }

        if let Some(pon) = Self::from_normal_matrix(&rows, 4) {
            Ok(pon)
        } else {
            Ok(Self {
                target_median_log2: vec![0.0; expected_targets],
                pca_components: Vec::new(),
                has_reference_baseline: false,
            })
        }
    }

    /// Load a CNV PoN TSV and strictly validate that `Chrom`, `Start`, and `End` match `idx`.
    pub fn from_tsv_for_index(path: &Path, idx: &MmapIndex) -> Result<Self> {
        let mut f = File::open(path).map_err(|e| crate::error::SpurfowlError::io_path(path, e))?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic).map_err(|e| crate::error::SpurfowlError::io_path(path, e))?;
        let is_gz = n >= 2 && magic == [0x1f, 0x8b];
        let f2 = File::open(path).map_err(|e| crate::error::SpurfowlError::io_path(path, e))?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(f2)))
        } else {
            Box::new(BufReader::new(f2))
        };
        let targets = idx.targets();
        let mut checked = 0usize;
        let mut mismatched = 0usize;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("Target_ID\t") {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 5 {
                continue;
            }
            let Ok(tid) = cols[0].parse::<usize>() else {
                continue;
            };
            let Some(t) = targets.get(tid) else {
                mismatched += 1;
                checked += 1;
                continue;
            };
            let cname = idx.chrom_name(t.chrom_id);
            let s_ok = cols[2].parse::<u32>().ok() == Some(t.core_start);
            let e_ok = cols[3].parse::<u32>().ok() == Some(t.core_end);
            checked += 1;
            if cols[1] != cname || !s_ok || !e_ok {
                mismatched += 1;
            }
        }
        if checked == 0 || mismatched > 0 {
            return Err(crate::error::SpurfowlError::Mismatch(format!(
                "CNV PoN {} does not match .sidx target coordinates ({mismatched}/{checked} targets mismatched)",
                path.display()
            )));
        }
        Self::from_tsv(path, targets.len())
    }
}

/// One segmented allele-specific copy-number region.
#[derive(Clone, Debug)]
pub struct CnvSegment {
    pub chrom_id: u32,
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub num_targets: usize,
    pub num_het_snps: usize,
    pub mean_log2r: f64,
    pub mean_baf: f64,
    pub mean_het_dp: f64,
    pub state: CnvState,
    pub major_cn: u8,
    pub minor_cn: u8,
}

/// One focal gene-level amplification or homozygous deletion event.
#[derive(Clone, Debug)]
pub struct FocalCnvEvent {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub gene: String,
    pub event_type: &'static str,
    pub num_targets: usize,
    pub mean_log2r: f64,
    pub est_copy_number: f64,
}

/// Complete WES CNV, cnLOH, focal event, and purity/ploidy report.
#[derive(Clone, Debug)]
pub struct CnvReport {
    pub segments: Vec<CnvSegment>,
    pub focal_events: Vec<FocalCnvEvent>,
    pub estimated_purity: f64,
    pub estimated_ploidy: f64,
    pub target_log2r: Vec<f64>,
    pub target_states: Vec<CnvState>,
}

/// Compute GC-bin and target-length normalized `log2(RPKM)` per target.
pub fn gc_and_length_normalized_log2_depth(idx: &MmapIndex, profile: &ProfileResult) -> Vec<f64> {
    let targets = idx.targets();
    let n = targets.len();
    if n == 0 {
        return Vec::new();
    }
    let total_reads: f64 = profile.target_read_counts.iter().sum::<u64>().max(1) as f64;
    let mut raw_log2 = vec![0.0f64; n];
    let mut gc_bins: [Vec<f64>; 10] = Default::default();

    for (i, t) in targets.iter().enumerate() {
        let len_kb = (t.seq_len.max(1) as f64) / 1000.0;
        let rc = profile.target_read_counts[i] as f64;
        let rpkm = (rc + 0.5) / (len_kb * (total_reads / 1e6).max(1e-6));
        let l2 = rpkm.max(1e-4).log2();
        raw_log2[i] = l2;
        let bin = ((t.gc_x1000 as usize) / 100).min(9);
        if rc > 0.0 {
            gc_bins[bin].push(l2);
        }
    }

    let mut all_pos: Vec<f64> = raw_log2
        .iter()
        .enumerate()
        .filter(|&(i, _)| profile.target_read_counts[i] > 0)
        .map(|(_, &v)| v)
        .collect();
    let global_med = median_f64(&mut all_pos);
    let mut bin_meds = [global_med; 10];
    for b in 0..10 {
        if gc_bins[b].len() >= 5 {
            bin_meds[b] = median_f64(&mut gc_bins[b]);
        }
    }

    for (i, t) in targets.iter().enumerate() {
        let bin = ((t.gc_x1000 as usize) / 100).min(9);
        raw_log2[i] -= bin_meds[bin];
    }
    raw_log2
}

/// Single-sample CNV + purity/ploidy entry point (delegates to full purity-aware engine).
pub fn call_cnv_and_purity(
    idx: &MmapIndex,
    profile: &ProfileResult,
    pon: Option<&CnvPonBaseline>,
) -> CnvReport {
    call_cnv_and_purity_full(idx, profile, None, pon, None, None)
}

/// Full allele-specific CNV, cnLOH, focal event, and iterative purity/ploidy engine supporting
/// matched-normal confirmed het-SNP injection and `.sann` `MaskedRegions` BAF filtering!
pub fn call_cnv_and_purity_full(
    idx: &MmapIndex,
    profile: &ProfileResult,
    normal_profile: Option<&ProfileResult>,
    pon: Option<&CnvPonBaseline>,
    ann: Option<&MmapAnn>,
    binding: Option<&SannBinding>,
) -> CnvReport {
    let targets = idx.targets();
    let n = targets.len();
    if n == 0 {
        return CnvReport {
            segments: Vec::new(),
            focal_events: Vec::new(),
            estimated_purity: 1.0,
            estimated_ploidy: 2.0,
            target_log2r: Vec::new(),
            target_states: Vec::new(),
        };
    }

    let mut log2r = gc_and_length_normalized_log2_depth(idx, profile);

    // If a matched normal is supplied without an explicit PoN, automatically build its baseline!
    let auto_pon = if pon.is_none() {
        normal_profile.map(|np| CnvPonBaseline::from_matched_normal(idx, np))
    } else {
        None
    };
    let eff_pon = pon.or(auto_pon.as_ref());

    // Subtract PoN / matched-normal baseline & project out top-K PCA noise components
    // using outlier-clipped log2R ([-1.0, 1.0]) for projection so focal MYC amps don't skew PCA!
    let has_ref_baseline = eff_pon.is_some_and(|p| p.has_reference_baseline);
    if let Some(p) = eff_pon {
        if p.target_median_log2.len() == n {
            for i in 0..n {
                log2r[i] -= p.target_median_log2[i];
            }
            for pc in &p.pca_components {
                if pc.len() == n {
                    let proj: f64 = log2r
                        .iter()
                        .zip(pc)
                        .map(|(&a, &b)| a.clamp(-1.0, 1.0) * b)
                        .sum();
                    for i in 0..n {
                        log2r[i] -= proj * pc[i];
                    }
                }
            }
        }
    }

    // Autosomal diploid median centering
    let mut auto_vals: Vec<f64> = targets
        .iter()
        .enumerate()
        .filter(|&(_, t)| !is_sex_or_mt(idx.chrom_name(t.chrom_id)))
        .map(|(i, _)| log2r[i])
        .collect();
    if !auto_vals.is_empty() {
        let center = median_f64(&mut auto_vals);
        for v in &mut log2r {
            *v -= center;
        }
    }

    // Sex-chromosome ploidy adjustment:
    // - Female-like sample (`chrY` absent, `chrX` diploid): exclude `chrY` from HMM & focal calling
    //   in BOTH single-sample and paired modes!
    // - Single-sample male-like sample (`chrX`/`chrY` haploid at log2R ≈ -1.0): shift non-PAR
    //   `chrX`/`chrY` by +1.0 (excluding diploid GRCh38 PAR1/PAR2!).
    let mut skip_chry = false;
    let chroms = idx.chroms();
    let is_non_par_sex = |cn: &str, t: &crate::index::TargetRecord| -> bool {
        let c_len = chroms[t.chrom_id as usize].length;
        if c_len <= 10_000_000 {
            return true;
        }
        match cn {
            "chrX" | "X" => t.core_start > 2_781_479 && t.core_end < 155_701_383,
            "chrY" | "Y" => t.core_start > 2_781_479 && t.core_end < 56_887_903,
            _ => false,
        }
    };
    if let Some(np) = normal_profile {
        let mut auto_b = 0u64;
        let mut auto_l = 0u64;
        let mut y_b = 0u64;
        let mut y_l = 0u64;
        for (i, t) in targets.iter().enumerate() {
            let cn = idx.chrom_name(t.chrom_id);
            if cn == "chrY" || cn == "Y" {
                if is_non_par_sex(cn, t) {
                    y_b += np.target_base_counts[i];
                    y_l += t.seq_len as u64;
                }
            } else if !is_sex_or_mt(cn) {
                auto_b += np.target_base_counts[i];
                auto_l += t.seq_len as u64;
            }
        }
        if auto_l > 0 && y_l > 0 {
            let auto_dp = auto_b as f64 / auto_l as f64;
            let y_dp = y_b as f64 / y_l as f64;
            if auto_dp >= 5.0 && y_dp < 0.08 * auto_dp {
                skip_chry = true;
            }
        }
    } else {
        let mut chrx_vals: Vec<f64> = Vec::new();
        let mut chry_vals: Vec<f64> = Vec::new();
        for (i, t) in targets.iter().enumerate() {
            let cn = idx.chrom_name(t.chrom_id);
            if (cn == "chrX" || cn == "X") && is_non_par_sex(cn, t) {
                chrx_vals.push(log2r[i]);
            } else if (cn == "chrY" || cn == "Y") && is_non_par_sex(cn, t) {
                chry_vals.push(log2r[i]);
            }
        }
        let chrx_med = if !chrx_vals.is_empty() {
            Some(median_f64(&mut chrx_vals))
        } else {
            None
        };
        let chry_med = if !chry_vals.is_empty() {
            Some(median_f64(&mut chry_vals))
        } else {
            None
        };
        let female_like = chry_med.is_some_and(|m| m <= -2.0)
            && chrx_med.is_none_or(|m| m >= -0.55);
        let male_like = !female_like
            && (chrx_med.is_some_and(|m| (-1.45..=-0.55).contains(&m))
                || chry_med.is_some_and(|m| (-1.50..=-0.45).contains(&m)));
        if female_like {
            skip_chry = true;
        } else if male_like {
            for (i, t) in targets.iter().enumerate() {
                let cn = idx.chrom_name(t.chrom_id);
                if (cn == "chrX" || cn == "X" || cn == "chrY" || cn == "Y")
                    && is_non_par_sex(cn, t)
                {
                    log2r[i] += 1.0;
                }
            }
        }
    }

    // Build matched-normal confirmed heterozygous SNP set when paired normal is available
    let normal_het_keys: Option<FxHashSet<u64>> = normal_profile.map(|np| {
        let mut set = FxHashSet::default();
        for (&gkey, &(_, _, nc)) in &np.tracked_sites {
            let ndp = nc.ref_cnt + nc.alt_cnt;
            if ndp >= 15 {
                let naf = nc.alt_cnt as f64 / ndp as f64;
                if (0.30..=0.70).contains(&naf) {
                    set.insert(gkey);
                }
            }
        }
        set
    });

    // Collect informative germline heterozygous BAF observations per target
    // (excluding HLA/MHC & SegDup masked regions!)
    let mut target_bafs: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n];
    for (&gkey, &(_, _, counts)) in &profile.tracked_sites {
        let dp = counts.ref_cnt + counts.alt_cnt;
        if dp < 15 {
            continue;
        }
        let (cid, pos) = unpack_genomic_key(gkey);
        if let (Some(a), Some(b)) = (ann, binding) {
            if let Some(ann_cid) = b.sidx_to_ann.get(cid as usize).copied().flatten() {
                if matches!(
                    a.is_masked(ann_cid, pos),
                    Some(MaskedRegionKind::Hla | MaskedRegionKind::SegDupParalog)
                ) {
                    continue;
                }
            }
        }
        let include = if let Some(ref nh) = normal_het_keys {
            // Paired mode: include ALL matched-normal confirmed hets (even 100%-purity LOH with af=0.0 or 1.0!)
            nh.contains(&gkey)
        } else {
            let af = counts.alt_cnt as f64 / dp as f64;
            (0.15..=0.85).contains(&af)
        };
        if include {
            if let Some(tid) = idx.find_target_at(cid, pos) {
                target_bafs[tid as usize].push((counts.alt_cnt, dp));
            }
        }
    }
    // DB-free BAF fallback: when no `.sann` tracked SNPs were loaded, harvest high-confidence
    // germline heterozygous SNVs directly from `normal_profile.alt_obs` (paired mode, preserving
    // 100%-purity LOH!) or `profile.alt_obs` (single-sample mode) so BAF & ploidy stay anchored!
    if profile.tracked_sites.is_empty() {
        if let Some(np) = normal_profile {
            for (&akey, nobs) in &np.alt_obs {
                let n_alt = nobs.total();
                if n_alt < 6 || nobs.mean_mapq() < 45.0 || nobs.mean_bq() < 25.0 {
                    continue;
                }
                let (cid, pos, _) = unpack_alt_key(akey);
                let n_dp = np.depth_at(idx, cid, pos).max(n_alt);
                if n_dp < 20 {
                    continue;
                }
                let n_af = n_alt as f64 / n_dp as f64;
                if !(0.32..=0.68).contains(&n_af) {
                    continue;
                }
                let t_alt = profile.alt_obs.get(&akey).map(|o| o.total()).unwrap_or(0);
                let t_dp = profile.depth_at(idx, cid, pos).max(t_alt);
                if t_dp < 15 {
                    continue;
                }
                if let Some(tid) = idx.find_target_at(cid, pos) {
                    target_bafs[tid as usize].push((t_alt, t_dp));
                }
            }
        } else {
            for (&akey, obs) in &profile.alt_obs {
                let alt = obs.total();
                if alt < 5 || obs.mean_mapq() < 45.0 || obs.mean_bq() < 25.0 {
                    continue;
                }
                let (cid, pos, _) = unpack_alt_key(akey);
                let dp = profile.depth_at(idx, cid, pos).max(alt);
                if dp < 20 {
                    continue;
                }
                let af = alt as f64 / dp as f64;
                if (0.20..=0.80).contains(&af) {
                    if let Some(tid) = idx.find_target_at(cid, pos) {
                        target_bafs[tid as usize].push((alt, dp));
                    }
                }
            }
        }
    }
    // Sort per-target BAF observations deterministically by (dp desc, alt desc) so `.take(5)`
    // is 100% invariant across HashMap iteration order and `.sprof` roundtrips!
    for bafs in &mut target_bafs {
        bafs.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| b.0.cmp(&a.0)));
    }

    // Calibrate HMM log2R dispersion & persistence when no PoN/matched-normal baseline is present:
    // un-denoised capture depth has ~0.55-0.85 exon-to-exon SD, which previously shattered diploid
    // exomes into 18,000+ spurious segments under hardcoded sigma=0.26!
    let (hmm_sigma, hmm_stay_p) = if has_ref_baseline {
        (0.26f64, 0.995f64)
    } else {
        let mut abs_auto: Vec<f64> = targets
            .iter()
            .enumerate()
            .filter(|&(_, t)| !is_sex_or_mt(idx.chrom_name(t.chrom_id)))
            .map(|(i, _)| log2r[i].abs())
            .collect();
        let mad = median_f64(&mut abs_auto);
        let emp_sigma = (1.4826 * mad).clamp(0.45, 0.90);
        (emp_sigma, 0.9985f64)
    };

    // Iterative Purity-Aware 7-State Viterbi HMM:
    // Pass 1: Moderate-purity (alpha=0.65, ploidy=2.0) pass to discover candidate altered segments
    let (segs_p1, _) =
        run_viterbi_hmm(idx, &log2r, &target_bafs, 0.65, 2.0, skip_chry, hmm_sigma, hmm_stay_p);
    // Estimate purity & ploidy strictly from autosomal segments (with folded-BAF bias correction
    // and diploid baseline regularization when no PoN/normal denoised capture depth!)
    let (mut purity, mut ploidy) = estimate_purity_ploidy(&segs_p1, has_ref_baseline);
    // Pass 2: Re-segment with purity/ploidy-calibrated expected log2R and BAF states!
    let (segments, target_states) =
        run_viterbi_hmm(idx, &log2r, &target_bafs, purity, ploidy, skip_chry, hmm_sigma, hmm_stay_p);
    // Final refinement of purity/ploidy on Pass 2 autosomal segments
    let (p2, pl2) = estimate_purity_ploidy(&segments, has_ref_baseline);
    if segments
        .iter()
        .any(|s| !is_sex_or_mt(&s.chrom) && s.state != CnvState::Neutral)
    {
        purity = p2;
        ploidy = pl2;
    }

    let focal_events = detect_focal_gene_events(
        idx,
        &log2r,
        normal_profile,
        has_ref_baseline,
        purity,
        ploidy,
        skip_chry,
    );

    CnvReport {
        segments,
        focal_events,
        estimated_purity: purity,
        estimated_ploidy: ploidy,
        target_log2r: log2r,
        target_states,
    }
}

#[inline]
fn is_sex_or_mt(chrom: &str) -> bool {
    matches!(chrom, "chrX" | "chrY" | "chrM" | "X" | "Y" | "MT" | "M")
}

#[allow(clippy::too_many_arguments)]
fn run_viterbi_hmm(
    idx: &MmapIndex,
    log2r: &[f64],
    target_bafs: &[Vec<(u32, u32)>],
    purity: f64,
    ploidy: f64,
    skip_chry: bool,
    base_sigma: f64,
    stay_p: f64,
) -> (Vec<CnvSegment>, Vec<CnvState>) {
    let targets = idx.targets();
    let mut segments: Vec<CnvSegment> = Vec::new();
    let mut target_states = vec![CnvState::Neutral; targets.len()];
    let stay_lp = stay_p.ln();
    let switch_lp = ((1.0 - stay_p) / 6.0).ln();
    const BAF_RHO: f64 = 0.03;

    let exp_lr: [f64; 7] = std::array::from_fn(|s| CnvState::ALL[s].expected_log2r_for(purity, ploidy));
    let exp_mu: [f64; 7] = std::array::from_fn(|s| CnvState::ALL[s].expected_baf_mu_for(purity));

    for (cid, chrom) in idx.chroms().iter().enumerate() {
        let cname = idx.chrom_name(cid as u32);
        if cname == "chrM" || cname == "MT" || (skip_chry && (cname == "chrY" || cname == "Y")) {
            continue;
        }
        let first = chrom.first_target as usize;
        let cnt = chrom.num_targets as usize;
        if cnt == 0 {
            continue;
        }
        let mut dp_mat = vec![[f64::NEG_INFINITY; 7]; cnt];
        let mut back = vec![[0usize; 7]; cnt];

        for local_i in 0..cnt {
            let tid = first + local_i;
            let lr = log2r[tid].clamp(-4.0, 4.0);
            let bafs = &target_bafs[tid];

            for (s_idx, &st) in CnvState::ALL.iter().enumerate() {
                let diff = lr - exp_lr[s_idx];
                let sigma = if st == CnvState::AmpHigh || st == CnvState::HomDel {
                    (base_sigma * 1.9).max(0.50)
                } else {
                    base_sigma
                };
                let mut emit = -0.5 * (diff / sigma).powi(2) - sigma.ln();

                // Overdispersed symmetric 2-component Beta-Binomial BAF emission (capped at 5 SNPs/target)
                let mu = exp_mu[s_idx];
                for &(k, n_dp) in bafs.iter().take(5) {
                    let ll1 = ln_betabinom_pmf(n_dp, k, mu, BAF_RHO);
                    let ll2 = ln_betabinom_pmf(n_dp, k, 1.0 - mu, BAF_RHO);
                    let hi = ll1.max(ll2);
                    emit += 0.65
                        * (hi
                            + ((ll1 - hi).exp() + (ll2 - hi).exp()).ln()
                            - std::f64::consts::LN_2);
                }

                if local_i == 0 {
                    let init_prior = if st == CnvState::Neutral { -0.1 } else { -2.0 };
                    dp_mat[0][s_idx] = init_prior + emit;
                } else {
                    let mut best_prev = 0usize;
                    let mut best_val = f64::NEG_INFINITY;
                    for (prev_s, &prev_v) in dp_mat[local_i - 1].iter().enumerate() {
                        let trans = if prev_s == s_idx { stay_lp } else { switch_lp };
                        let v = prev_v + trans;
                        if v > best_val {
                            best_val = v;
                            best_prev = prev_s;
                        }
                    }
                    dp_mat[local_i][s_idx] = best_val + emit;
                    back[local_i][s_idx] = best_prev;
                }
            }
        }

        let mut states = vec![2usize; cnt];
        let mut best_end = 2usize;
        let mut best_end_v = f64::NEG_INFINITY;
        for (s, &v) in dp_mat[cnt - 1].iter().enumerate() {
            if v > best_end_v {
                best_end_v = v;
                best_end = s;
            }
        }
        states[cnt - 1] = best_end;
        for i in (1..cnt).rev() {
            states[i - 1] = back[i][states[i]];
        }
        for i in 0..cnt {
            target_states[first + i] = CnvState::ALL[states[i]];
        }

        let mut i = 0usize;
        while i < cnt {
            let st_idx = states[i];
            let mut j = i + 1;
            while j < cnt && states[j] == st_idx {
                j += 1;
            }
            let st = CnvState::ALL[st_idx];
            let first_t = &targets[first + i];
            let last_t = &targets[first + j - 1];
            let mean_lr = log2r[first + i..first + j].iter().sum::<f64>() / (j - i) as f64;
            let mut baf_sum = 0.0f64;
            let mut dp_sum = 0.0f64;
            let mut baf_n = 0usize;
            for bafs in &target_bafs[(first + i)..(first + j)] {
                for &(k, dp) in bafs {
                    let af = k as f64 / dp as f64;
                    baf_sum += af.max(1.0 - af);
                    dp_sum += dp as f64;
                    baf_n += 1;
                }
            }
            let mean_baf = if baf_n > 0 {
                baf_sum / baf_n as f64
            } else {
                0.50
            };
            let mean_het_dp = if baf_n > 0 {
                dp_sum / baf_n as f64
            } else {
                50.0
            };
            let (maj, min) = st.total_cn();
            segments.push(CnvSegment {
                chrom_id: cid as u32,
                chrom: idx.chrom_name(cid as u32).to_owned(),
                start: first_t.core_start,
                end: last_t.core_end,
                num_targets: j - i,
                num_het_snps: baf_n,
                mean_log2r: mean_lr,
                mean_baf,
                mean_het_dp,
                state: st,
                major_cn: maj,
                minor_cn: min,
            });
            i = j;
        }
    }

    (segments, target_states)
}

fn detect_focal_gene_events(
    idx: &MmapIndex,
    log2r: &[f64],
    normal_profile: Option<&ProfileResult>,
    has_ref_baseline: bool,
    purity: f64,
    ploidy: f64,
    skip_chry: bool,
) -> Vec<FocalCnvEvent> {
    let mut by_gene: FxHashMap<(u32, String), (u32, u32, Vec<usize>)> = FxHashMap::default();
    for ci in idx.core_intervals() {
        let cname = idx.chrom_name(ci.chrom_id);
        if cname == "chrM" || cname == "MT" || (skip_chry && (cname == "chrY" || cname == "Y")) {
            continue;
        }
        let g = idx.str_of(ci.gene_name);
        if g.is_empty() || g == "." {
            continue;
        }
        let entry = by_gene
            .entry((ci.chrom_id, g.to_owned()))
            .or_insert_with(|| (ci.start_1based, ci.end_1based, Vec::new()));
        entry.0 = entry.0.min(ci.start_1based);
        entry.1 = entry.1.max(ci.end_1based);
        let tid = ci.target_id as usize;
        if !entry.2.contains(&tid) {
            entry.2.push(tid);
        }
    }

    let targets = idx.targets();
    let alpha = purity.clamp(0.15, 1.0);
    let psi = ploidy.clamp(1.2, 6.0);
    let denom = alpha * psi + (1.0 - alpha) * 2.0;
    let amp_cn_thresh = (psi * 2.5).max(5.0);
    let mut events = Vec::new();
    for ((cid, gene), (start, end, tids)) in by_gene {
        let mean_lr = tids.iter().map(|&i| log2r[i]).sum::<f64>() / tids.len().max(1) as f64;
        // Invert purity/ploidy-aware log2R model:
        //   2^mean_lr = (alpha * CN + (1 - alpha) * 2) / (alpha * ploidy + (1 - alpha) * 2)
        let cn = ((2.0f64.powf(mean_lr) * denom - (1.0 - alpha) * 2.0) / alpha).clamp(0.0, 50.0);
        // Require a matched normal (>=10x mean depth on this gene) or PoN reference baseline
        // confirming capture before calling focal CNVs so uncaptured/unevenly captured exons
        // never flood baseline-free single-sample runs with false Focal_Amp or Focal_HomDel calls!
        let has_valid_baseline = if let Some(np) = normal_profile {
            let norm_dp: f64 = tids
                .iter()
                .map(|&i| np.target_base_counts[i] as f64 / targets[i].seq_len.max(1) as f64)
                .sum::<f64>()
                / tids.len().max(1) as f64;
            norm_dp >= 10.0
        } else {
            has_ref_baseline
        };
        let event_type = if !has_valid_baseline {
            None
        } else if cn >= amp_cn_thresh && mean_lr >= 0.80 {
            Some("Focal_Amp")
        } else if cn <= 0.65 && mean_lr <= -0.60 {
            Some("Focal_HomDel")
        } else {
            None
        };
        if let Some(et) = event_type {
            events.push(FocalCnvEvent {
                chrom: idx.chrom_name(cid).to_owned(),
                start,
                end,
                gene,
                event_type: et,
                num_targets: tids.len(),
                mean_log2r: mean_lr,
                est_copy_number: cn,
            });
        }
    }
    events.sort_unstable_by(|a, b| a.chrom.cmp(&b.chrom).then_with(|| a.start.cmp(&b.start)));
    events
}

/// Expected folded major-allele BAF `E[max(X, 1-X)]` under finite-depth overdispersed
/// Beta-Binomial sampling (`rho = 0.025`), eliminating Jensen's inequality bias where true
/// diploid `mu = 0.50` het SNPs at 30–60× depth average `~0.56–0.58` folded BAF!
#[inline]
fn expected_folded_baf(mu: f64, mean_dp: f64) -> f64 {
    let m = mu.max(1.0 - mu).clamp(0.50, 0.995);
    let dp = mean_dp.max(15.0);
    let var = m * (1.0 - m) * (1.0 / dp + 0.025);
    let sd = var.sqrt().max(1e-4);
    let d = m - 0.5;
    let z = d / (sd * std::f64::consts::SQRT_2);
    let exp_f = 0.5
        + d * regularized_gamma_p(0.5, z * z)
        + sd * (2.0 / std::f64::consts::PI).sqrt() * (-(d * d) / (2.0 * sd * sd)).exp();
    exp_f.clamp(0.50, 0.995)
}

/// Grid-search Tumor Purity (`0.20..=1.00`) and Ploidy (`1.6..=4.4`) minimizing target-normalized
/// weighted squared error across ALL autosomal segments (using finite-depth folded-BAF
/// expectations + diploid baseline regularization when single-sample capture depth is un-denoised!).
fn estimate_purity_ploidy(segments: &[CnvSegment], has_ref_baseline: bool) -> (f64, f64) {
    let min_seg_targets = if has_ref_baseline { 2 } else { 4 };
    let auto_segs: Vec<&CnvSegment> = segments
        .iter()
        .filter(|s| !is_sex_or_mt(&s.chrom) && s.num_targets >= min_seg_targets)
        .collect();
    let total_auto_targets: usize = auto_segs.iter().map(|s| s.num_targets).sum();
    if total_auto_targets == 0 {
        return (1.0, 2.0);
    }

    let lr_thresh = if has_ref_baseline { 0.25 } else { 0.42 };
    let baf_excess_thresh = if has_ref_baseline { 0.07 } else { 0.09 };
    let min_hets = if has_ref_baseline { 3 } else { 5 };

    let mut altered_targets = 0usize;
    let mut baf_imbalanced_targets = 0usize;
    let mut large_lr_targets = 0usize;
    for s in &auto_segs {
        let exp_bal = expected_folded_baf(0.50, s.mean_het_dp);
        let baf_imb = s.num_het_snps >= min_hets && (s.mean_baf - exp_bal) >= baf_excess_thresh;
        let lr_alt = s.mean_log2r.abs() >= lr_thresh;
        if baf_imb {
            baf_imbalanced_targets += s.num_targets;
        }
        if lr_alt && s.num_targets >= 8 {
            large_lr_targets += s.num_targets;
        }
        if s.state != CnvState::Neutral || lr_alt || baf_imb {
            altered_targets += s.num_targets;
        }
    }
    let alt_frac = altered_targets as f64 / total_auto_targets as f64;
    if has_ref_baseline {
        if altered_targets < 4 || alt_frac < 0.05 {
            return (1.0, 2.0);
        }
    } else {
        // Without a matched normal or PoN, raw WES capture depth is un-denoised; require either
        // genuine BAF allelic imbalance (>=5% of autosomal targets) OR large coherent multi-target
        // log2R shifts (>=12% of autosomal targets in >=8-target segments) before leaving diploid!
        let baf_frac = baf_imbalanced_targets as f64 / total_auto_targets as f64;
        let large_lr_frac = large_lr_targets as f64 / total_auto_targets as f64;
        if altered_targets < 10 || alt_frac < 0.08 || (baf_frac < 0.05 && large_lr_frac < 0.12) {
            return (1.0, 2.0);
        }
    }

    let mut best_loss = f64::INFINITY;
    let mut best_purity = 1.0f64;
    let mut best_ploidy = 2.0f64;
    let total_w = total_auto_targets as f64;
    let diploid_reg = if has_ref_baseline {
        0.015
    } else if (baf_imbalanced_targets as f64 / total_w) < 0.08 {
        0.08
    } else {
        0.03
    };

    for p_step in 4..=20 {
        let alpha = p_step as f64 * 0.05; // 0.20 .. 1.00
        for psi_step in 16..=44 {
            let psi = psi_step as f64 * 0.1; // 1.6 .. 4.4
            let mut loss = 0.0f64;
            let mut cn_weighted_sum = 0.0f64;
            let denom = alpha * psi + (1.0 - alpha) * 2.0;

            for seg in &auto_segs {
                let w = seg.num_targets as f64 / total_w;
                let exp_bal = expected_folded_baf(0.50, seg.mean_het_dp);
                let baf_imb = seg.num_het_snps >= min_hets
                    && (seg.mean_baf - exp_bal) >= baf_excess_thresh;
                let strongly_altered = if has_ref_baseline {
                    seg.mean_log2r.abs() >= 0.25 || baf_imb
                } else {
                    baf_imb || (seg.num_targets >= 10 && seg.mean_log2r.abs() >= 0.45)
                };
                let mut best_seg_err = f64::INFINITY;
                let mut best_cn = 2.0f64;
                for &(maj, min) in &[
                    (0u8, 0u8),
                    (1, 0),
                    (1, 1),
                    (2, 0),
                    (2, 1),
                    (2, 2),
                    (3, 1),
                    (3, 2),
                    (4, 0),
                    (4, 1),
                    (5, 1),
                ] {
                    if maj == 1 && min == 1 && strongly_altered {
                        continue;
                    }
                    let cn = (maj + min) as f64;
                    let exp_lr = ((alpha * cn + (1.0 - alpha) * 2.0).max(0.05) / denom).log2();
                    let err_lr = (seg.mean_log2r - exp_lr).powi(2);
                    let err_baf = if seg.num_het_snps >= 3 {
                        let raw_baf = (alpha * (maj as f64) + (1.0 - alpha))
                            / (alpha * cn + (1.0 - alpha) * 2.0).max(0.1);
                        let exp_folded = expected_folded_baf(raw_baf, seg.mean_het_dp);
                        5.0 * (seg.mean_baf - exp_folded).powi(2)
                    } else {
                        0.0
                    };
                    let tot = err_lr + err_baf;
                    if tot < best_seg_err {
                        best_seg_err = tot;
                        best_cn = cn;
                    }
                }
                loss += w * best_seg_err;
                cn_weighted_sum += w * best_cn;
            }
            // Normalized genome-wide CN consistency + diploid parsimony regularization
            loss += 0.08 * (cn_weighted_sum - psi).powi(2) + diploid_reg * (psi - 2.0).powi(2);
            if loss < best_loss {
                best_loss = loss;
                best_purity = alpha;
                best_ploidy = psi;
            }
        }
    }
    (best_purity, best_ploidy)
}

fn median_f64(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_unstable_by(|a, b| a.total_cmp(b));
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        0.5 * (vals[mid - 1] + vals[mid])
    }
}

fn normalize_vec(v: &mut [f64]) -> f64 {
    let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    if norm > 0.0 {
        for x in v.iter_mut() {
            *x /= norm;
        }
    }
    norm
}

/// Write per-target `.cnv.tsv.gz` with target coordinates, GC, `Log2R`, HMM state, and copy number.
pub fn write_cnv_targets_tsv_gz(path: &Path, idx: &MmapIndex, report: &CnvReport) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
    writeln!(
        w,
        "Target_ID\tChrom\tStart\tEnd\tGene\tGC\tLog2R\tState\tMajor_CN\tMinor_CN"
    )?;
    for (i, t) in idx.targets().iter().enumerate() {
        let lr = report.target_log2r.get(i).copied().unwrap_or(0.0);
        let st = report.target_states.get(i).copied().unwrap_or(CnvState::Neutral);
        let (maj, min) = st.total_cn();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.4}\t{}\t{}\t{}",
            i,
            idx.chrom_name(t.chrom_id),
            t.core_start,
            t.core_end,
            idx.str_of(t.gene_name),
            t.gc_x1000 as f64 / 1000.0,
            lr,
            st.as_str(),
            maj,
            min
        )?;
    }
    w.flush()?;
    let gz = w.into_inner().map_err(|e| e.into_error())?;
    gz.finish()?;
    Ok(())
}

pub fn write_cnv_segments_tsv(path: &Path, report: &CnvReport) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Chrom\tStart\tEnd\tNum_Targets\tNum_Het_SNPs\tMean_Log2R\tMean_BAF\tState\tMajor_CN\tMinor_CN"
    )?;
    for s in &report.segments {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}",
            s.chrom,
            s.start,
            s.end,
            s.num_targets,
            s.num_het_snps,
            s.mean_log2r,
            s.mean_baf,
            s.state.as_str(),
            s.major_cn,
            s.minor_cn
        )?;
    }
    w.flush()?;
    Ok(())
}

pub fn write_cnv_focal_tsv(path: &Path, report: &CnvReport) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Chrom\tStart\tEnd\tGene\tEvent_Type\tNum_Targets\tMean_Log2R\tEst_CN"
    )?;
    for e in &report.focal_events {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.2}",
            e.chrom,
            e.start,
            e.end,
            e.gene,
            e.event_type,
            e.num_targets,
            e.mean_log2r,
            e.est_copy_number
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_purity_aware_cnv_state_expectations_and_betabinom() {
        // At 40% purity, diploid ploidy=2.0:
        // HemDel (1,0) -> expected log2R = log2((0.4*1 + 0.6*2)/2) = log2(0.8) = -0.3219
        // cnLOH (2,0)  -> expected log2R = 0.0, expected BAF = (0.4*2 + 0.6)/2 = 0.70
        let lr_hem = CnvState::HemDel.expected_log2r_for(0.40, 2.0);
        assert!((lr_hem - 0.8f64.log2()).abs() < 1e-6);
        let baf_cnloh = CnvState::CnLoh.expected_baf_mu_for(0.40);
        assert!((baf_cnloh - 0.70).abs() < 1e-6);

        // Beta-Binomial is finite and peaks at k ≈ n * mu even at deep DP=400!
        let ll_peak = ln_betabinom_pmf(400, 280, 0.70, 0.03);
        let ll_off = ln_betabinom_pmf(400, 200, 0.70, 0.03);
        assert!(ll_peak.is_finite() && ll_peak > ll_off);
    }

    #[test]
    fn test_single_sample_diploid_ploidy_guard_and_paired_triploid() {
        // 1. Noisy single-sample diploid germline (like HG002 without PoN/normal):
        //    capture log2R jitter ±0.35, balanced folded BAF ~0.57 at 45x -> MUST stay Ploidy = 2.0!
        let mut germ_segs = Vec::new();
        for i in 0..20u32 {
            let lr = if i % 3 == 0 {
                -0.35
            } else if i % 3 == 1 {
                0.32
            } else {
                0.02
            };
            germ_segs.push(CnvSegment {
                chrom_id: i % 10,
                chrom: format!("chr{}", (i % 10) + 1),
                start: 1000 + i * 100_000,
                end: 50_000 + i * 100_000,
                num_targets: 15,
                num_het_snps: 25,
                mean_log2r: lr,
                mean_baf: 0.57,
                mean_het_dp: 45.0,
                state: if lr < -0.25 {
                    CnvState::HemDel
                } else if lr > 0.25 {
                    CnvState::Gain21
                } else {
                    CnvState::Neutral
                },
                major_cn: 1,
                minor_cn: 1,
            });
        }
        let (p_germ, pl_germ) = estimate_purity_ploidy(&germ_segs, false);
        assert!(
            (pl_germ - 2.0).abs() < 1e-6 && (p_germ - 1.0).abs() < 1e-6,
            "Single-sample diploid germline must stay (1.0, 2.0), got ({p_germ:.2}, {pl_germ:.2})"
        );

        // 2. Paired near-triploid aneuploid tumor (like HCC1395: 100% purity, ploidy ~2.8):
        //    30% CN=2 LOH (2,0), 50% CN=3 (2,1), 20% CN=4 (3,1) -> true mean CN = 2.9!
        let tri_segs = vec![
            CnvSegment {
                chrom_id: 0,
                chrom: "chr1".into(),
                start: 1,
                end: 100_000,
                num_targets: 30,
                num_het_snps: 60,
                mean_log2r: (2.0f64 / 2.9).log2(),
                mean_baf: 0.98,
                mean_het_dp: 50.0,
                state: CnvState::CnLoh,
                major_cn: 2,
                minor_cn: 0,
            },
            CnvSegment {
                chrom_id: 1,
                chrom: "chr2".into(),
                start: 1,
                end: 100_000,
                num_targets: 50,
                num_het_snps: 100,
                mean_log2r: (3.0f64 / 2.9).log2(),
                mean_baf: 0.67,
                mean_het_dp: 50.0,
                state: CnvState::Gain21,
                major_cn: 2,
                minor_cn: 1,
            },
            CnvSegment {
                chrom_id: 2,
                chrom: "chr3".into(),
                start: 1,
                end: 100_000,
                num_targets: 20,
                num_het_snps: 40,
                mean_log2r: (4.0f64 / 2.9).log2(),
                mean_baf: 0.75,
                mean_het_dp: 50.0,
                state: CnvState::BalGain22,
                major_cn: 3,
                minor_cn: 1,
            },
        ];
        let (p_tri, pl_tri) = estimate_purity_ploidy(&tri_segs, true);
        assert!(
            p_tri >= 0.90 && (2.7..=3.1).contains(&pl_tri),
            "Paired near-triploid tumor must recover purity ~1.0 & ploidy ~2.9, got ({p_tri:.2}, {pl_tri:.2})"
        );
    }
}
