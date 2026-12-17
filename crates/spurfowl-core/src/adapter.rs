//! Automatic Wave-0 3'-adapter / 2-color NovaSeq poly-G / paired-end dovetail detection
//! and zero-allocation streaming trimming backed by `genomics-core::adapter` (`AdapterConfig::dna_wes()`).

pub use genomics_core::adapter::{
    compute_paired_trim, find_3p_adapter_pos, find_pe_dovetail_len, trim_polyg_3p_len,
    AdapterConfig, AdapterProfile, PairTrimResult, SingleTrimResult,
    DEFAULT_MIN_PE_DOVETAIL_OV as MIN_PE_DOVETAIL_OV, DEFAULT_MIN_POLYG_LEN as MIN_POLYG_LEN,
    DEFAULT_MIN_TRIMMED_LEN as MIN_TRIMMED_LEN, KNOWN_3P_ADAPTERS, MAX_WAVE0_PROBE,
};

use crate::io::{PairedQualChunk, QualFastqChunk};

/// Deterministically probe Wave-0 paired-end chunks to build an [`AdapterProfile`] using WES presets.
#[inline]
pub fn probe_adapter_profile_paired(chunks: &[PairedQualChunk]) -> AdapterProfile {
    genomics_core::adapter::probe_adapter_profile_paired(chunks, AdapterConfig::dna_wes())
}

/// Deterministically probe Wave-0 single-end chunks to build an [`AdapterProfile`] using WES presets.
#[inline]
pub fn probe_adapter_profile_single(chunks: &[QualFastqChunk]) -> AdapterProfile {
    genomics_core::adapter::probe_adapter_profile_single(chunks, AdapterConfig::dna_wes())
}

/// Compute zero-allocation trimmed length `(len, trimmed_adapter, trimmed_polyg)` for a single-end read.
#[inline]
pub fn compute_single_trim(r1: &[u8], profile: &AdapterProfile) -> (usize, bool, bool) {
    let res = genomics_core::adapter::compute_single_trim(r1, profile);
    (res.len, res.trimmed_adapter, res.trimmed_polyg)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::revcomp;

    #[test]
    fn test_pe_dovetail_trims_short_5bp_truseq_and_unknown_adapters() {
        let bio = b"CGTACGTGCTAGCTAGCTGATCGATCGATGCTAGCTGACTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATGCTAGCTGACTAGCTAGCT";
        let rc_bio = revcomp(bio);
        let mut r1 = bio.to_vec();
        r1.extend_from_slice(b"GATCG");
        let mut r2 = rc_bio.clone();
        r2.extend_from_slice(b"GGCCA");
        assert_eq!(find_pe_dovetail_len(&r1, &r2), Some(bio.len()));

        let prof = AdapterProfile::default();
        let tr = compute_paired_trim(&r1, &r2, &prof);
        assert!(tr.trimmed_dovetail);
        assert_eq!(tr.r1_len, bio.len());
        assert_eq!(tr.r2_len, bio.len());
    }

    #[test]
    fn test_polyg_and_wave0_custom_adapter_detection() {
        let bio = b"ACGTACGTACGTACGTTGCATGCATGCATGCAATCGATCGATCGATCGATCGATCGATCGATCT";
        let rc_bio = revcomp(bio);
        let custom1 = b"TTGGAACCGGTTACGT";
        let custom2 = b"CCAAGGTTCCAATGCA";

        let mut ch = PairedQualChunk::with_capacity(32, false);
        for i in 0..20 {
            let mut r1 = bio.to_vec();
            r1.extend_from_slice(custom1);
            let mut r2 = rc_bio.clone();
            r2.extend_from_slice(custom2);
            let q = vec![b'I'; r1.len()];
            ch.r1.seqs.extend_from_slice(&r1);
            ch.r1.quals.extend_from_slice(&q);
            ch.r1.offsets.push(ch.r1.seqs.len() as u32);
            ch.r1.name_hashes.push(i as u64);
            ch.r2.seqs.extend_from_slice(&r2);
            ch.r2.quals.extend_from_slice(&q);
            ch.r2.offsets.push(ch.r2.seqs.len() as u32);
            ch.r2.name_hashes.push(i as u64);
        }
        let prof = probe_adapter_profile_paired(&[ch]);
        assert_eq!(prof.detected_r1_adapter.as_deref(), Some(&custom1[..12]));
        assert_eq!(prof.detected_r2_adapter.as_deref(), Some(&custom2[..12]));

        let mut poly = bio.to_vec();
        poly.extend_from_slice(b"GGGGGGGGGGGG");
        assert_eq!(trim_polyg_3p_len(&poly), Some(bio.len()));
    }

    #[test]
    fn test_clean_non_dovetail_pair_untouched() {
        let r1 = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let r2 = b"TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG";
        let prof = AdapterProfile::default();
        let tr = compute_paired_trim(r1, r2, &prof);
        assert!(!tr.any_trimmed());
        assert_eq!(tr.r1_len, r1.len());
        assert_eq!(tr.r2_len, r2.len());
    }

    #[test]
    fn test_lowercase_fastq_adapter_and_dovetail_trimming() {
        let bio = b"cgtacgtgctagctagctgatcgatcgatgctagctgactagctgatcgatcgtagctagct";
        let rc_bio = revcomp(bio);
        let mut r1 = bio.to_vec();
        r1.extend_from_slice(b"agatcggaagagcacacgtct");
        let mut r2: Vec<u8> = rc_bio.iter().map(|b| b.to_ascii_lowercase()).collect();
        r2.extend_from_slice(b"agatcggaagagcgtcgtgta");
        assert_eq!(find_pe_dovetail_len(&r1, &r2), Some(bio.len()));
    }
}
