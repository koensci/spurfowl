//! DNA cell-line authentication (DepMap/CCLE), 2-line cross-contamination mixture deconvolution,
//! and cohort pairwise sample-swap kinship matrix.
//!
//! Phase 3 hardened design:
//! - Log-space Binomial / Beta-Binomial genotype likelihoods — completely immune to `f64::exp`
//!   underflow even at `DP >= 1000`!
//! - Calibrated 2-line cross-contamination mixture deconvolution (`(1 - α) * A + α * B`) using
//!   overdispersed Beta-Binomial (`rho = 0.03`) + genotyping-error floor, screening ALL DB lines as
//!   partner `B` against the top-2 primary candidates, and strictly requiring:
//!   (a) mixture beats HWE population null (`LOD_mix >= 5.0`),
//!   (b) `delta_bic >= 20.0` over the best single line under the SAME Beta-Binomial model, AND
//!   (c) `>= 3` informative homozygous sites of primary `A` (`A = HomRef` & `B != HomRef`, or
//!   `A = HomAlt` & `B != HomAlt`) showing minor-allele support consistent with `alpha`
//!   — preventing BOTH primary patient tumors AND pure aneuploid/LOH cell lines from false
//!   `Cross_Contaminated` flags!

use crate::cnv::ln_betabinom_pmf;
use crate::error::Result;
use crate::pileup::{pack_genomic_key, ProfileResult};
use crate::sann::{CellLineGenotype, MmapAnn, SannBinding};
use crate::variants::ln_binom;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum FingerprintStatus {
    ConfirmedMatch,
    SameDonorSubline,
    CrossContaminated,
    NovelOrUnlisted,
    InsufficientCoverage,
}

impl FingerprintStatus {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::ConfirmedMatch => "Confirmed_Match",
            Self::SameDonorSubline => "Same_Donor_Subline",
            Self::CrossContaminated => "Cross_Contaminated",
            Self::NovelOrUnlisted => "Novel_or_Unlisted",
            Self::InsufficientCoverage => "Insufficient_Coverage",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CellLineMatch {
    pub model_id: String,
    pub name: String,
    pub patient_id: String,
    pub lineage: String,
    pub lod_score: f64,
    pub concordance: f64,
    pub opp_hom_count: usize,
    pub sites_compared: usize,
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

#[derive(Clone, Debug)]
pub struct SampleFingerprintReport {
    pub status: FingerprintStatus,
    pub sites_covered: usize,
    pub total_fp_snps: usize,
    pub top_matches: Vec<CellLineMatch>,
    pub mixture_call: Option<CellLineMixtureCall>,
}

/// Compact per-sample genotype vector at `.sann` `FpSnps` (or common BAF SNPs) for cohort kinship.
#[derive(Clone, Debug)]
pub struct SampleGenotypeVector {
    pub sample_name: String,
    /// `0=HomRef, 1=Het, 2=HomAlt, 3=Missing`.
    pub genotypes: Vec<u8>,
}

/// Pairwise cohort kinship / sample-swap classification row.
#[derive(Clone, Debug)]
pub struct PairwiseKinshipRow {
    pub sample_a: String,
    pub sample_b: String,
    pub shared_sites: usize,
    pub concordance: f64,
    pub opp_hom_count: usize,
    pub ibs_score: f64,
    pub relationship: &'static str,
}

#[inline]
fn ln_binom_pmf(n: u32, k: u32, p: f64) -> f64 {
    let pc = p.clamp(1e-6, 1.0 - 1e-6);
    ln_binom(n, k) + (k as f64) * pc.ln() + ((n - k) as f64) * (1.0 - pc).ln()
}

#[inline]
fn log_sum_exp2(a: f64, b: f64) -> f64 {
    let hi = a.max(b);
    hi + ((a - hi).exp() + (b - hi).exp()).ln()
}

#[inline]
fn log_sum_exp3(a: f64, b: f64, c: f64) -> f64 {
    let hi = a.max(b).max(c);
    hi + ((a - hi).exp() + (b - hi).exp() + (c - hi).exp()).ln()
}

/// Robust overdispersed Beta-Binomial log-likelihood with a 3% genotyping-error/LOH uniform floor
/// so a single DB genotyping error or CNA/LOH BAF shift never causes false mixture calls!
#[inline]
fn robust_af_ll(dp: u32, alt: u32, expected_af: f64) -> f64 {
    const MIX_RHO: f64 = 0.03;
    let ll_bb = ln_betabinom_pmf(dp, alt, expected_af, MIX_RHO);
    let ll_unif = -(dp as f64 + 1.0).ln();
    log_sum_exp2((0.97f64).ln() + ll_bb, (0.03f64).ln() + ll_unif)
}

/// Authenticate a DNA sample against `.sann` cell-line reference genotypes using log-space
/// Binomial LOD AND calibrated 2-line cross-contamination mixture deconvolution!
pub fn fingerprint_dna_sample(
    profile: &ProfileResult,
    ann: &MmapAnn,
    binding: &SannBinding,
    min_dp: u32,
) -> SampleFingerprintReport {
    let fp_snps = ann.fp_snps();
    let n_snps = fp_snps.len();
    let n_lines = ann.cell_lines().len();

    let mut obs: Vec<Option<(u32, u32, f64)>> = vec![None; n_snps];
    let mut covered = 0usize;
    for (i, fp) in fp_snps.iter().enumerate() {
        if let Some(tid) = binding.ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() {
            if let Some(&(tr, ta, c)) = profile.tracked_sites.get(&pack_genomic_key(tid, fp.pos)) {
                if tr != fp.ref_base() || ta != fp.alt_base() {
                    continue;
                }
                let dp = c.ref_cnt + c.alt_cnt;
                if dp >= min_dp {
                    obs[i] = Some((c.ref_cnt, c.alt_cnt, (fp.maf as f64).clamp(0.05, 0.50)));
                    covered += 1;
                }
            }
        }
    }

    if n_lines == 0 || covered < 10 {
        return SampleFingerprintReport {
            status: FingerprintStatus::InsufficientCoverage,
            sites_covered: covered,
            total_fp_snps: n_snps,
            top_matches: Vec::new(),
            mixture_call: None,
        };
    }

    let eps = 0.002f64;
    // Precompute per-site HWE population null log-likelihood under the SAME robust Beta-Binomial model!
    let mut site_ll_null_bb = vec![0.0f64; n_snps];
    for (si, ob) in obs.iter().enumerate() {
        if let Some((r, a, maf)) = *ob {
            let dp = r + a;
            let q = 1.0 - maf;
            site_ll_null_bb[si] = log_sum_exp3(
                (q * q).ln() + robust_af_ll(dp, a, eps),
                (2.0 * maf * q).ln() + robust_af_ll(dp, a, 0.5),
                (maf * maf).ln() + robust_af_ll(dp, a, 1.0 - eps),
            );
        }
    }

    let mut scored: Vec<(usize, CellLineMatch)> = Vec::with_capacity(n_lines);
    for (cl_idx, cl) in ann.cell_lines().iter().enumerate() {
        let mut ll_match = 0.0f64;
        let mut ll_null = 0.0f64;
        let mut concordant = 0usize;
        let mut compared = 0usize;
        let mut opp_hom = 0usize;

        for (si, ob) in obs.iter().enumerate() {
            let Some((r, a, maf)) = *ob else {
                continue;
            };
            let gt = ann.cell_line_gt(cl_idx, si);
            if gt == CellLineGenotype::Missing {
                continue;
            }
            compared += 1;
            let dp = r + a;
            let af = a as f64 / dp as f64;

            let lp_rr = ln_binom_pmf(dp, a, eps);
            let lp_ra = ln_binom_pmf(dp, a, 0.5);
            let lp_aa = ln_binom_pmf(dp, a, 1.0 - eps);

            let lp_g = match gt {
                CellLineGenotype::HomRef => log_sum_exp3(
                    (0.985f64).ln() + lp_rr,
                    (0.010f64).ln() + lp_ra,
                    (0.005f64).ln() + lp_aa,
                ),
                CellLineGenotype::Het => log_sum_exp3(
                    (0.05f64).ln() + lp_rr,
                    (0.90f64).ln() + lp_ra,
                    (0.05f64).ln() + lp_aa,
                ),
                CellLineGenotype::HomAlt => log_sum_exp3(
                    (0.005f64).ln() + lp_rr,
                    (0.010f64).ln() + lp_ra,
                    (0.985f64).ln() + lp_aa,
                ),
                CellLineGenotype::Missing => continue,
            };
            let q = 1.0 - maf;
            let lp_null = log_sum_exp3(
                (q * q).ln() + lp_rr,
                (2.0 * maf * q).ln() + lp_ra,
                (maf * maf).ln() + lp_aa,
            );

            ll_match += lp_g;
            ll_null += lp_null;

            let obs_gt = if af < 0.15 {
                0u8
            } else if af > 0.85 {
                2u8
            } else {
                1u8
            };
            match (gt, obs_gt) {
                (CellLineGenotype::HomRef, 0)
                | (CellLineGenotype::Het, 1)
                | (CellLineGenotype::HomAlt, 2) => concordant += 1,
                (CellLineGenotype::HomRef, 2) | (CellLineGenotype::HomAlt, 0) => opp_hom += 1,
                _ => {}
            }
        }

        if compared == 0 {
            continue;
        }
        let lod = (ll_match - ll_null) / std::f64::consts::LN_10;
        let conc = concordant as f64 / compared as f64;
        scored.push((
            cl_idx,
            CellLineMatch {
                model_id: ann.str_of(cl.model_id).to_owned(),
                name: ann.str_of(cl.name).to_owned(),
                patient_id: ann.str_of(cl.patient_id).to_owned(),
                lineage: ann.str_of(cl.lineage).to_owned(),
                lod_score: lod,
                concordance: conc,
                opp_hom_count: opp_hom,
                sites_compared: compared,
            },
        ));
    }

    scored.sort_unstable_by(|a, b| b.1.lod_score.total_cmp(&a.1.lod_score));

    // 2-line cross-contamination mixture deconvolution:
    // Screen ALL DB lines as candidate partner B against the top-2 primary candidates A!
    // Check minor-allele homozygous sites BEFORE skipping on `top_is_pure` so 5–14% cross-contamination
    // mixtures (whose minor AF stays below the 0.15 `obs_gt` threshold) are never bypassed!
    let mut mixture_call: Option<CellLineMixtureCall> = None;
    if scored.len() >= 2 {
        let top_cl = scored[0].0;
        let top_minor_hom_count = obs
            .iter()
            .enumerate()
            .filter(|&(si, ob)| {
                let Some((r, a, _)) = *ob else {
                    return false;
                };
                let dp = r + a;
                match ann.cell_line_gt(top_cl, si) {
                    CellLineGenotype::HomRef => a >= 2 && (a as f64 / dp as f64) >= 0.03,
                    CellLineGenotype::HomAlt => r >= 2 && (r as f64 / dp as f64) >= 0.03,
                    _ => false,
                }
            })
            .count();
        let top_is_pure = scored[0].1.lod_score >= 5.0
            && scored[0].1.concordance >= 0.96
            && scored[0].1.opp_hom_count == 0
            && top_minor_hom_count < 3;
        if !top_is_pure {
            let mut best_mix: Option<(usize, usize, f64, f64, f64, usize, usize)> = None;
            let n_prim = scored.len().min(2);

            for idx_a in 0..n_prim {
                let cl_a = scored[idx_a].0;
                // Quick pre-check: identify homozygous sites of A that actually carry minor reads (>= 3% AF and >= 2 reads)
                // so unrelated lines and pure aneuploid/LOH lines are filtered fast and accurately!
                let mut a_hom_minor_sites: Vec<(usize, CellLineGenotype)> = Vec::new();
                for (si, ob) in obs.iter().enumerate() {
                    let Some((r, a, _)) = *ob else { continue };
                    let dp = r + a;
                    let ga = ann.cell_line_gt(cl_a, si);
                    match ga {
                        CellLineGenotype::HomRef if a >= 2 && (a as f64 / dp as f64) >= 0.03 => {
                            a_hom_minor_sites.push((si, ga));
                        }
                        CellLineGenotype::HomAlt if r >= 2 && (r as f64 / dp as f64) >= 0.03 => {
                            a_hom_minor_sites.push((si, ga));
                        }
                        _ => {}
                    }
                }
                if a_hom_minor_sites.len() < 3 {
                    continue;
                }

                // Screen ALL other cell lines in the DB (fast pre-filter on `a_hom_minor_sites`!)
                for (idx_b, item_b) in scored.iter().enumerate() {
                    if idx_b == idx_a {
                        continue;
                    }
                    let cl_b = item_b.0;
                    // Fast O(|minor_sites|) filter: B must explain >= 3 of A's minor-allele homozygous sites!
                    let mut explained_hom = 0usize;
                    for &(si, ga) in &a_hom_minor_sites {
                        let gb = ann.cell_line_gt(cl_b, si);
                        if gb != CellLineGenotype::Missing && gb != ga {
                            explained_hom += 1;
                        }
                    }
                    if explained_hom < 3 {
                        continue;
                    }

                    let mut shared_sites = 0usize;
                    let mut ll_a_shared = 0.0f64;
                    let mut ll_b_shared = 0.0f64;
                    let mut ll_null_shared = 0.0f64;
                    for (si, ob) in obs.iter().enumerate() {
                        let Some((r, a, _)) = *ob else { continue };
                        let ga = ann.cell_line_gt(cl_a, si);
                        let gb = ann.cell_line_gt(cl_b, si);
                        if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
                            continue;
                        }
                        shared_sites += 1;
                        let dp = r + a;
                        ll_a_shared += robust_af_ll(dp, a, gt_expected_af(ga, eps));
                        ll_b_shared += robust_af_ll(dp, a, gt_expected_af(gb, eps));
                        ll_null_shared += site_ll_null_bb[si];
                    }
                    if shared_sites < 10 {
                        continue;
                    }
                    let best_single_ll = ll_a_shared.max(ll_b_shared);
                    let mut best_ab_ll = f64::NEG_INFINITY;
                    let mut best_alpha = 0.0f64;

                    // Grid over contaminant fraction alpha in [0.05 .. 0.50] (step 0.05)
                    for step in 1..=10 {
                        let alpha = step as f64 * 0.05;
                        let mut ll_mix = 0.0f64;
                        for (si, ob) in obs.iter().enumerate() {
                            let Some((r, a, _)) = *ob else { continue };
                            let ga = ann.cell_line_gt(cl_a, si);
                            let gb = ann.cell_line_gt(cl_b, si);
                            if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
                                continue;
                            }
                            let dp = r + a;
                            let fa = gt_dosage_af(ga);
                            let fb = gt_dosage_af(gb);
                            let raw_p = (1.0 - alpha) * fa + alpha * fb;
                            let p = (raw_p * (1.0 - eps) + (1.0 - raw_p) * eps).clamp(1e-5, 1.0 - 1e-5);
                            ll_mix += robust_af_ll(dp, a, p);
                        }
                        if ll_mix > best_ab_ll {
                            best_ab_ll = ll_mix;
                            best_alpha = alpha;
                        }
                    }

                    // CRITICAL GATES:
                    // 1. Mixture MUST strongly beat the HWE population null (`mix_lod >= 5.0`) -> eliminates primary tumors!
                    // 2. Mixture MUST beat the best single line under the SAME Beta-Binomial model (`delta_bic >= 20.0`) -> eliminates CNA/LOH!
                    // 3. >= 3 discordant homozygous sites of A explained by B (verified above)!
                    let mix_lod = (best_ab_ll - ll_null_shared) / std::f64::consts::LN_10;
                    let delta_bic =
                        2.0 * (best_ab_ll - best_single_ll) - 2.0 * (shared_sites as f64).ln();
                    if mix_lod >= 5.0
                        && delta_bic >= 20.0
                        && best_alpha >= 0.05
                        && best_mix.is_none_or(|(_, _, _, _, prev_bic, _, _)| delta_bic > prev_bic)
                    {
                        best_mix = Some((
                            idx_a,
                            idx_b,
                            best_alpha,
                            mix_lod,
                            delta_bic,
                            explained_hom,
                            shared_sites,
                        ));
                    }
                }
            }

            if let Some((prim_i, contam_i, c_frac, mix_lod, delta_bic, disc_hom, sites)) = best_mix {
                mixture_call = Some(CellLineMixtureCall {
                    primary_model_id: scored[prim_i].1.model_id.clone(),
                    primary_name: scored[prim_i].1.name.clone(),
                    contaminant_model_id: scored[contam_i].1.model_id.clone(),
                    contaminant_name: scored[contam_i].1.name.clone(),
                    contaminant_fraction: c_frac,
                    mixture_lod: mix_lod,
                    delta_bic,
                    discordant_hom_sites: disc_hom,
                    sites_compared: sites,
                });
            }
        }
    }

    let mut matches: Vec<CellLineMatch> = scored.into_iter().take(5).map(|(_, m)| m).collect();
    matches.truncate(5);

    let status = if mixture_call.is_some() {
        FingerprintStatus::CrossContaminated
    } else {
        match matches.first() {
            Some(top)
                if top.lod_score >= 5.0 && top.concordance >= 0.90 && top.opp_hom_count <= 2 =>
            {
                FingerprintStatus::ConfirmedMatch
            }
            Some(top) if top.lod_score >= 3.0 && top.concordance >= 0.80 => {
                FingerprintStatus::SameDonorSubline
            }
            _ => FingerprintStatus::NovelOrUnlisted,
        }
    };

    SampleFingerprintReport {
        status,
        sites_covered: covered,
        total_fp_snps: n_snps,
        top_matches: matches,
        mixture_call,
    }
}

#[inline]
const fn gt_dosage_af(gt: CellLineGenotype) -> f64 {
    match gt {
        CellLineGenotype::HomRef => 0.0,
        CellLineGenotype::Het => 0.5,
        CellLineGenotype::HomAlt => 1.0,
        CellLineGenotype::Missing => 0.5,
    }
}

#[inline]
fn gt_expected_af(gt: CellLineGenotype, eps: f64) -> f64 {
    match gt {
        CellLineGenotype::HomRef => eps,
        CellLineGenotype::Het => 0.5,
        CellLineGenotype::HomAlt => 1.0 - eps,
        CellLineGenotype::Missing => 0.5,
    }
}

/// Extract a compact genotype vector from a sample's tracked sites (sorted deterministically by key).
pub fn extract_genotype_vector(
    sample_name: &str,
    profile: &ProfileResult,
    site_keys: &[u64],
    min_dp: u32,
) -> SampleGenotypeVector {
    let mut gts = Vec::with_capacity(site_keys.len());
    for &k in site_keys {
        if let Some(&(_, _, c)) = profile.tracked_sites.get(&k) {
            let dp = c.ref_cnt + c.alt_cnt;
            if dp >= min_dp {
                let af = c.alt_cnt as f64 / dp as f64;
                let g = if af < 0.15 {
                    0
                } else if af > 0.85 {
                    2
                } else {
                    1
                };
                gts.push(g);
                continue;
            }
        }
        gts.push(3);
    }
    SampleGenotypeVector {
        sample_name: sample_name.to_owned(),
        genotypes: gts,
    }
}

/// Compute pairwise IBS / concordance / sample-swap classification between two genotype vectors.
pub fn compare_genotype_vectors(
    a: &SampleGenotypeVector,
    b: &SampleGenotypeVector,
) -> PairwiseKinshipRow {
    let n = a.genotypes.len().min(b.genotypes.len());
    let mut shared = 0usize;
    let mut exact = 0usize;
    let mut ibs_sum = 0.0f64;
    let mut opp_hom = 0usize;

    for i in 0..n {
        let ga = a.genotypes[i];
        let gb = b.genotypes[i];
        if ga >= 3 || gb >= 3 {
            continue;
        }
        shared += 1;
        let diff = ga.abs_diff(gb);
        if diff == 0 {
            exact += 1;
            ibs_sum += 1.0;
        } else if diff == 1 {
            ibs_sum += 0.5;
        } else {
            opp_hom += 1;
        }
    }

    let conc = if shared > 0 {
        exact as f64 / shared as f64
    } else {
        0.0
    };
    let ibs = if shared > 0 {
        ibs_sum / shared as f64
    } else {
        0.0
    };
    let opp_rate = if shared > 0 {
        opp_hom as f64 / shared as f64
    } else {
        0.0
    };

    let rel = if shared < 10 {
        "Insufficient_SNPs"
    } else if conc >= 0.90 && opp_rate <= 0.02 {
        "Same_Donor_Confirmed"
    } else if ibs >= 0.85 && opp_rate <= 0.05 {
        "Same_Donor_Subline"
    } else if ibs >= 0.72 && opp_rate <= 0.03 {
        // Extreme genome-wide tumor LOH (e.g. HCC1395) shifts 0/1 -> 0/0 or 1/1 (IBS=0.5, opp_hom=0),
        // whereas unrelated donor swaps produce 15-25% opposite homozygotes!
        "Same_Donor_Tumor_LOH"
    } else {
        "SAMPLE_SWAP_MISMATCH"
    };

    PairwiseKinshipRow {
        sample_a: a.sample_name.clone(),
        sample_b: b.sample_name.clone(),
        shared_sites: shared,
        concordance: conc,
        opp_hom_count: opp_hom,
        ibs_score: ibs,
        relationship: rel,
    }
}

pub fn write_fingerprint_tsv(path: &Path, report: &SampleFingerprintReport) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Rank\tStatus\tModel_ID\tName\tPatient_ID\tLineage\tLOD\tConcordance\tOpp_Hom\tSites_Compared\tMixture_Call"
    )?;
    let mix_str = match &report.mixture_call {
        Some(m) => format!(
            "{}({:.0}%)+{}({:.0}%)|LOD={:.1}|dBIC={:.1}",
            m.primary_name,
            (1.0 - m.contaminant_fraction) * 100.0,
            m.contaminant_name,
            m.contaminant_fraction * 100.0,
            m.mixture_lod,
            m.delta_bic
        ),
        None => ".".to_owned(),
    };
    for (i, m) in report.top_matches.iter().enumerate() {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.4}\t{}\t{}\t{}",
            i + 1,
            report.status.as_str(),
            m.model_id,
            m.name,
            m.patient_id,
            m.lineage,
            m.lod_score,
            m.concordance,
            m.opp_hom_count,
            m.sites_compared,
            if i == 0 { mix_str.as_str() } else { "." }
        )?;
    }
    w.flush()?;
    Ok(())
}

pub fn write_kinship_tsv(path: &Path, rows: &[PairwiseKinshipRow]) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Sample_A\tSample_B\tShared_Sites\tConcordance\tOpp_Hom\tIBS_Score\tRelationship"
    )?;
    for r in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{:.4}\t{}\t{:.4}\t{}",
            r.sample_a, r.sample_b, r.shared_sites, r.concordance, r.opp_hom_count, r.ibs_score, r.relationship
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_log_space_binom_no_underflow_at_dp_1000() {
        let lp_rr = ln_binom_pmf(1000, 2, 0.002);
        let lp_ra = ln_binom_pmf(1000, 2, 0.5);
        let lp_aa = ln_binom_pmf(1000, 2, 0.998);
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
        use crate::sann::{bind_sann_to_sidx, build_sann_from_files, BuildDbConfig, MmapAnn};
        use crate::index::{build_index_from_memory, IndexBuildConfig, MmapIndex, TargetIntervalInput};
        use crate::pileup::{pack_genomic_key, StreamQcStats, TrackedSiteCounts};
        use crate::microbial::MicrobialAccum;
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
                // ACH-A and ACH-B are opposite homozygotes at 20 sites, shared hom at 10 sites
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

        // Simulate 92% LINE_A + 8% LINE_B mixture at 100x depth (8% AF stays < 0.15 so obs_gt == LINE_A -> 100% concordance!)
        let mut tracked = FxHashMap::default();
        for s in 0..30u32 {
            let pos = 200 + s * 100;
            let (r, a) = if s < 10 {
                (92, 8) // A=HomRef, B=HomAlt -> 8% ALT
            } else if s < 20 {
                (8, 92) // A=HomAlt, B=HomRef -> 8% REF
            } else {
                (100, 0)
            };
            tracked.insert(
                pack_genomic_key(0, pos),
                (b'A', b'G', TrackedSiteCounts { ref_cnt: r, alt_cnt: a, other_cnt: 0 }),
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
