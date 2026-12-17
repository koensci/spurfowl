//! DNA linear seed-and-extend aligner with L1 open-addressing seeding, paired `R1 ∩ R2`
//! target intersection, `i16` SIMD-friendly Kogge-Stone banded Gotoh affine-gap DP,
//! concordant whole-genome competitive decoy validation, calibrated MAPQ, and cross-target mate rescue.

pub mod extend;
pub mod seed;

pub use extend::{align_paired_reads, align_single_read, AlignScratch};
pub use genomics_core::gotoh::CigarOp;
pub use seed::SeedScratch;

use genomics_core::gotoh::GotohConfig;
use smallvec::SmallVec;

/// Alignment and scoring configuration shared identically across target and competitive decoy scoring.
#[derive(Clone, Debug)]
pub struct AlignConfig {
    /// Match reward (default `+2`).
    pub match_score: i32,
    /// Mismatch penalty (default `-4`).
    pub mismatch_penalty: i32,
    /// Ambiguous `'N'` base score (default `-1`).
    pub ambig_score: i32,
    /// Affine gap open penalty (default `-6`; 1-bp indel costs `gap_open + gap_extend = -7`).
    pub gap_open: i32,
    /// Affine gap extend penalty (default `-1`).
    pub gap_extend: i32,
    /// Soft-clip penalty per end when semi-global alignment clips overhanging bases (default `-5`).
    pub clip_penalty: i32,
    /// Unpaired decoy penalty when neither mate finds a concordant decoy pair (default `-25`).
    pub unpaired_decoy_penalty: i32,
    /// Minimum alignment score as a fraction of `read_len * match_score` (default `0.55`).
    pub min_score_frac: f32,
    /// Half-bandwidth for banded Gotoh affine-gap DP (default `24` bp).
    pub band_width: usize,
    /// Maximum candidate target clusters evaluated per read (default `12`).
    pub max_target_candidates: usize,
    /// Maximum candidate decoy clusters evaluated per read (default `8`).
    pub max_decoy_candidates: usize,
    /// Maximum paired-end fragment insert size in bp (default `1200`).
    pub max_insert_size: u32,
    /// Enable anchored cross-target mate rescue when one mate maps cleanly and the other misses seeding.
    pub enable_mate_rescue: bool,
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_penalty: -4,
            ambig_score: -1,
            gap_open: -6,
            gap_extend: -1,
            clip_penalty: -5,
            unpaired_decoy_penalty: -25,
            min_score_frac: 0.55,
            band_width: 24,
            max_target_candidates: 12,
            max_decoy_candidates: 8,
            max_insert_size: 1200,
            enable_mate_rescue: true,
        }
    }
}

impl AlignConfig {
    /// Convert scoring and band parameters into [`genomics_core::gotoh::GotohConfig`].
    #[inline]
    pub const fn to_gotoh_config(&self) -> GotohConfig {
        GotohConfig {
            match_score: self.match_score,
            mismatch_penalty: self.mismatch_penalty,
            ambig_score: self.ambig_score,
            gap_open: self.gap_open,
            gap_extend: self.gap_extend,
            clip_penalty: self.clip_penalty,
            min_score_frac: self.min_score_frac,
            band_width: self.band_width,
        }
    }
}

/// A single linear DNA read alignment inside a `.sidx` padded target.
#[derive(Clone, Debug)]
pub struct ReadAlignment {
    pub target_id: u32,
    pub chrom_id: u32,
    /// 0-based start offset of aligned reference bases inside `target_id`.
    pub local_start: u32,
    /// 1-based genomic start coordinate of the first aligned reference base.
    pub genomic_start: u32,
    /// Reference bases consumed by alignment (`M` + `D`).
    pub ref_len: u32,
    /// `true` if the read aligned to the reverse-complement strand of the reference.
    pub is_rc: bool,
    /// Best alignment score (`AS1`).
    pub score: i32,
    /// Best competing score across other targets and competitive genomic decoys (`AS2`).
    pub second_best_score: i32,
    /// Best competitive decoy alignment score (`0` if no decoy competed).
    pub decoy_best_score: i32,
    /// Calibrated Phred-scaled mapping quality (`0..=60`).
    pub mapq: u8,
    pub mismatches: u16,
    pub indels: u16,
    pub left_clip: u16,
    pub right_clip: u16,
    pub cigar: SmallVec<[CigarOp; 8]>,
}

impl ReadAlignment {
    /// Unclipped 5' genomic coordinate (Picard MarkDuplicates semantics):
    /// - Forward read: `genomic_start - left_clip`
    /// - Reverse read: `genomic_start + ref_len - 1 + right_clip`
    #[inline]
    pub const fn unclipped_5p(&self) -> u32 {
        if !self.is_rc {
            self.genomic_start.saturating_sub(self.left_clip as u32)
        } else {
            self.genomic_start
                .saturating_add(self.ref_len.saturating_sub(1))
                .saturating_add(self.right_clip as u32)
        }
    }

    #[inline]
    pub const fn total_clips(&self) -> u16 {
        self.left_clip.saturating_add(self.right_clip)
    }

    #[inline]
    pub fn has_indel_or_clip(&self) -> bool {
        self.indels > 0 || self.left_clip >= 5 || self.right_clip >= 5
    }
}

/// Outcome of aligning a single-end DNA read.
#[derive(Clone, Debug)]
pub enum SingleAlignOutcome {
    Mapped(ReadAlignment),
    OffTargetDecoy { decoy_score: i32 },
    Unmapped,
}

/// Outcome of aligning a paired-end DNA read pair `(R1, R2)`.
#[derive(Clone, Debug)]
pub enum PairedAlignOutcome {
    Concordant {
        r1: ReadAlignment,
        r2: ReadAlignment,
        pair_score: i32,
        pair_second_best: i32,
        pair_mapq: u8,
        insert_size: u32,
        /// `true` for F1R2 (`R1` fwd, `R2` rev), `false` for F2R1 (`R1` rev, `R2` fwd).
        is_f1r2: bool,
    },
    SingleMapped {
        r1: Option<ReadAlignment>,
        r2: Option<ReadAlignment>,
    },
    OffTargetDecoy,
    Unmapped,
}

/// Compute calibrated Phred-scaled MAPQ (`0..=60`) from primary score `as1`, runner-up score
/// `as2` (across targets AND concordant whole-genome competitive decoys), and near-tie count.
#[inline]
pub fn compute_mapq(as1: i32, as2: i32, max_possible: i32, near_ties: u32) -> u8 {
    genomics_core::gotoh::compute_mapq_uncapped(as1, as2, max_possible, near_ties)
}
