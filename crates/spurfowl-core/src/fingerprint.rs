//! DNA WES DepMap/CCLE cell-line authentication, 2-line cross-contamination mixture deconvolution,
//! and cohort pairwise sample-swap kinship backed by `genomics-qc::fingerprint`.

pub use genomics_qc::fingerprint::{
    authenticate_sample, compute_cohort_pairwise_kinship, estimate_verifybamid_contam,
    read_fp_sites_tsv_gz, write_fp_sites_tsv_gz, write_fpdb, write_kinship_tsv as qc_write_kinship_tsv,
    AssayProfile, CellLineInfo, CellLineMatch, FingerprintConfig, FingerprintPanel,
    FingerprintStatus, FpSnpMeta, InMemoryFingerprintPanel, MixtureCall, MmapFpdb, OwnedCellLine,
    PairwiseKinshipRow, RefFreeContamReport, SampleFingerprintReport as QcFingerprintReport,
    SampleGenotypeVector, SiteCounts,
};

use crate::error::Result;
use crate::pileup::{pack_genomic_key, ProfileResult};
use crate::sann::{CellLineGenotype, MmapAnn, SannBinding};
use std::path::Path;

/// Thin [`FingerprintPanel`] adapter over [`MmapAnn`] (`.sann v1` or `.lann v1`).
pub struct AnnFingerprintPanel<'a> {
    ann: &'a MmapAnn,
}

impl<'a> AnnFingerprintPanel<'a> {
    #[inline]
    pub const fn new(ann: &'a MmapAnn) -> Self {
        Self { ann }
    }
}

impl FingerprintPanel for AnnFingerprintPanel<'_> {
    #[inline]
    fn num_snps(&self) -> usize {
        self.ann.fp_snps().len()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.ann.fp_snps()[snp_idx].maf
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.ann.fp_snps()[snp_idx].is_chrx()
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let fp = &self.ann.fp_snps()[snp_idx];
        let cname = self
            .ann
            .chrom_names()
            .get(fp.chrom_id as usize)
            .map(String::as_str)
            .unwrap_or(".");
        (cname, fp.pos)
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.ann.cell_lines().len()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let cl = &self.ann.cell_lines()[cl_idx];
        CellLineInfo {
            model_id: self.ann.str_of(cl.model_id),
            name: self.ann.str_of(cl.name),
            patient_id: self.ann.str_of(cl.patient_id),
            lineage: self.ann.str_of(cl.lineage),
            synonyms: self.ann.str_of(cl.synonyms),
        }
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.ann.cell_line_gt(cl_idx, snp_idx)
    }
}

/// Detected 2-cell-line cross-contamination mixture `(1 - alpha) * primary + alpha * contaminant`.
#[derive(Clone, Debug)]
pub struct CellLineMixtureCall {
    pub primary_model_id: String,
    pub primary_name: String,
    pub contaminant_model_id: String,
    pub contaminant_name: String,
    pub contaminant_fraction: f64,
    pub mixture_lod: f64,
    pub delta_bic: f64,
    pub discordant_hom_sites: usize,
    pub sites_compared: usize,
}

/// Spurfowl sample cell-line authentication & mixture report (backed by `genomics-qc`).
#[derive(Clone, Debug)]
pub struct SampleFingerprintReport {
    pub status: FingerprintStatus,
    pub sites_covered: usize,
    pub total_fp_snps: usize,
    pub top_matches: Vec<CellLineMatch>,
    pub mixture_call: Option<CellLineMixtureCall>,
    pub raw: QcFingerprintReport,
}

/// Authenticate a profiled DNA sample against `.sann` / `.lann` cell-line genotypes via `genomics-qc`.
pub fn fingerprint_dna_sample(
    profile: &ProfileResult,
    ann: &MmapAnn,
    binding: &SannBinding,
    min_dp: u32,
) -> SampleFingerprintReport {
    let fp_snps = ann.fp_snps();
    let mut counts = vec![SiteCounts::default(); fp_snps.len()];
    for (si, fp) in fp_snps.iter().enumerate() {
        let Some(tid) = binding.ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() else {
            continue;
        };
        let gkey = pack_genomic_key(tid, fp.pos);
        if let Some(&(tr, ta, c)) = profile.tracked_sites.get(&gkey) {
            if tr == fp.ref_base() && ta == fp.alt_base() {
                counts[si] = SiteCounts::from_ref_alt(c.ref_cnt, c.alt_cnt);
            }
        }
    }

    let panel = AnnFingerprintPanel::new(ann);
    let mut cfg = FingerprintConfig::for_profile(AssayProfile::DnaWes);
    cfg.min_dp = min_dp;
    let raw = authenticate_sample(&panel, &counts, &cfg, None);
    let mixture_call = raw.mixture.as_ref().map(|m| CellLineMixtureCall {
        primary_model_id: m.primary_model_id.clone(),
        primary_name: m.primary_name.clone(),
        contaminant_model_id: m.contaminant_model_id.clone(),
        contaminant_name: m.contaminant_name.clone(),
        contaminant_fraction: m.alpha,
        mixture_lod: m.mixture_lod,
        delta_bic: m.delta_bic,
        discordant_hom_sites: m.supporting_loci,
        sites_compared: m.informative_loci,
    });
    SampleFingerprintReport {
        status: raw.status,
        sites_covered: raw.sites_covered,
        total_fp_snps: raw.total_fp_snps,
        top_matches: raw.top_matches.clone(),
        mixture_call,
        raw,
    }
}

/// Extract a compact genotype vector over `site_keys` for pairwise kinship & sample-swap QC.
pub fn extract_genotype_vector(
    sample_name: &str,
    profile: &ProfileResult,
    site_keys: &[u64],
    min_dp: u32,
) -> SampleGenotypeVector {
    let mut calls = rustc_hash::FxHashMap::default();
    calls.reserve(site_keys.len());
    for &gkey in site_keys {
        if let Some(&(_, _, c)) = profile.tracked_sites.get(&gkey) {
            let dp = c.ref_cnt + c.alt_cnt;
            if dp >= min_dp {
                let af = c.alt_cnt as f64 / dp as f64;
                let gt = if af >= 0.85 {
                    CellLineGenotype::HomAlt
                } else if af >= 0.15 {
                    CellLineGenotype::Het
                } else {
                    CellLineGenotype::HomRef
                };
                calls.insert(gkey, (gt, af as f32, dp));
            }
        }
    }
    SampleGenotypeVector {
        sample_name: sample_name.to_owned(),
        assay_hint: "WES".to_owned(),
        calls,
    }
}

/// Compute pairwise sample-swap kinship between two samples via `genomics-qc`
/// (with `min_shared_sites = 10` so compact targeted DNA panels are classified cleanly).
pub fn compare_genotype_vectors(
    a: &SampleGenotypeVector,
    b: &SampleGenotypeVector,
) -> PairwiseKinshipRow {
    genomics_qc::fingerprint::compute_cohort_pairwise_kinship_with_min_sites(
        &[a.clone(), b.clone()],
        10,
    )
    .into_iter()
    .next()
    .unwrap_or_else(|| PairwiseKinshipRow {
        sample_a: a.sample_name.clone(),
        sample_b: b.sample_name.clone(),
        shared_sites: 0,
        concordant_sites: 0,
        concordance: 0.0,
        hom_both_count: 0,
        opp_hom_count: 0,
        opp_hom_rate: 0.0,
        relationship: "Insufficient_Overlap",
    })
}

pub fn write_fingerprint_tsv(
    path: &Path,
    sample_name: &str,
    report: &SampleFingerprintReport,
) -> Result<()> {
    genomics_qc::fingerprint::write_fingerprint_tsv(path, sample_name, &report.raw)?;
    Ok(())
}

pub fn write_kinship_tsv(path: &Path, rows: &[PairwiseKinshipRow]) -> Result<()> {
    qc_write_kinship_tsv(path, rows)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use genomics_core::stats::{log_binomial_pmf, log_sum_exp3};
    use std::fs::File;

    #[test]
    fn test_log_space_binom_no_underflow_at_dp_1000() {
        let lp_rr = log_binomial_pmf(2, 1000, 0.002);
        let lp_ra = log_binomial_pmf(2, 1000, 0.500);
        let lp_aa = log_binomial_pmf(2, 1000, 0.998);
        assert!(lp_rr.is_finite() && lp_ra.is_finite() && lp_aa.is_finite());
        let lse = log_sum_exp3(
            (0.985f64).ln() + lp_rr,
            (0.010f64).ln() + lp_ra,
            (0.005f64).ln() + lp_aa,
        );
        assert!(lse.is_finite() && lse > -20.0);
    }

    #[test]
    fn test_cell_line_8pct_mixture_not_bypassed_by_top_is_pure() {
        use crate::index::{
            build_index_from_memory, IndexBuildConfig, MmapIndex, TargetIntervalInput,
        };
        use crate::microbial::MicrobialAccum;
        use crate::pileup::{pack_genomic_key, StreamQcStats, TrackedSiteCounts};
        use crate::sann::{bind_sann_to_sidx, build_sann_from_files, BuildDbConfig, MmapAnn};
        use rustc_hash::FxHashMap;
        use std::io::Write;

        let dir = tempfile::tempdir().unwrap();
        let chr1 = vec![b'A'; 4000];
        let sidx_path = dir.path().join("fp.sidx");
        build_index_from_memory(
            &[("chr1".into(), chr1)],
            &[TargetIntervalInput {
                chrom: "chr1".into(),
                start_1based: 100,
                end_1based: 3800,
                gene_name: "FP1".into(),
            }],
            &sidx_path,
            &IndexBuildConfig {
                minimizer_k: 17,
                enable_decoys: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&sidx_path).unwrap();

        let fp_tsv = dir.path().join("fp.tsv");
        let cl_gt = dir.path().join("gt.tsv");
        let cl_meta = dir.path().join("meta.tsv");
        {
            let mut fw = File::create(&fp_tsv).unwrap();
            let mut cw = File::create(&cl_gt).unwrap();
            writeln!(fw, "chrom\tpos\tref\talt\tmaf").unwrap();
            writeln!(cw, "chrom\tpos\tref\talt\tACH-A\tACH-B").unwrap();
            for s in 0..30u32 {
                let pos = 200 + s * 100;
                writeln!(fw, "chr1\t{pos}\tA\tG\t0.40").unwrap();
                let (ga, gb) = if s < 10 {
                    (0, 2)
                } else if s < 20 {
                    (2, 0)
                } else {
                    (0, 0)
                };
                writeln!(cw, "chr1\t{pos}\tA\tG\t{ga}\t{gb}").unwrap();
            }
            let mut mw = File::create(&cl_meta).unwrap();
            writeln!(mw, "ModelID,CellLineName,PatientID,OncotreeLineage").unwrap();
            writeln!(mw, "ACH-A,LINE_A,PT_A,Lung").unwrap();
            writeln!(mw, "ACH-B,LINE_B,PT_B,Breast").unwrap();
        }
        let sann_path = dir.path().join("fp.sann");
        build_sann_from_files(
            &sann_path,
            &BuildDbConfig {
                fp_snps_path: Some(fp_tsv),
                cell_lines_gt_path: Some(cl_gt),
                cell_lines_meta_path: Some(cl_meta),
                ..BuildDbConfig::default()
            },
        )
        .unwrap();
        let ann = MmapAnn::open(&sann_path).unwrap();
        let binding = bind_sann_to_sidx(&ann, &idx);

        let mut tracked = FxHashMap::default();
        for s in 0..30u32 {
            let pos = 200 + s * 100;
            let (r, a) = if s < 10 {
                (92, 8)
            } else if s < 20 {
                (8, 92)
            } else {
                (100, 0)
            };
            tracked.insert(
                pack_genomic_key(0, pos),
                (
                    b'A',
                    b'G',
                    TrackedSiteCounts {
                        ref_cnt: r,
                        alt_cnt: a,
                        other_cnt: 0,
                    },
                ),
            );
        }
        let prof = ProfileResult {
            target_depth: vec![100u16; idx.header().total_padded_bp as usize],
            depth_overflow: FxHashMap::default(),
            alt_obs: FxHashMap::default(),
            bg_tiles: Vec::new(),
            bg_tile_offsets: vec![0; idx.targets().len()],
            target_read_counts: vec![100; idx.targets().len()],
            target_base_counts: vec![10_000; idx.targets().len()],
            assembled_variants: Vec::new(),
            active_haplotypes: Vec::new(),
            indel_hints: FxHashMap::default(),
            tracked_sites: tracked,
            msi_counts: Vec::new(),
            microbial_accum: MicrobialAccum::default(),
            qc: StreamQcStats::default(),
        };
        let fp = fingerprint_dna_sample(&prof, &ann, &binding, 20);
        assert_eq!(
            fp.status,
            FingerprintStatus::CrossContaminated,
            "8% 2-line mixture must be caught, got {:?}",
            fp
        );
        let mix = fp.mixture_call.expect("Mixture call should be populated");
        assert!(
            (0.05..=0.12).contains(&mix.contaminant_fraction),
            "Expected contaminant_fraction ~0.08, got {:.3}",
            mix.contaminant_fraction
        );
    }
}
