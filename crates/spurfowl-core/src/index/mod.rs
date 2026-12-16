//! Zero-copy `mmap` `.sidx` v3 padded-target + whole-genome competitive decoy index
//! with exact 1-bit `TargetCoreBitmap`, per-exon `CoreIntervals`, cache-compact SoA
//! minimizer tables (`u32` offsets + `u32` keys + inline single-hit `MinSlot`), sparse
//! `TargetAmbigRuns` (`N` mask), and embedded `MsiLoci`.

pub mod build;
pub mod format;

pub use build::{
    build_index_from_files, build_index_from_memory, for_each_fasta_chrom, IndexBuildConfig,
    IndexBuildStats, TargetIntervalInput,
};
pub use format::{
    AmbigRunRecord, ChromRecord, CoreIntervalRecord, DecoyRecord, IndexHeader, MinSlot,
    MinimizerLookup, MmapIndex, MsiLocusRecord, PackedSeedHit, SectionEntry, SectionTag, StrRef,
    TargetRecord, FLAG_HAS_AMBIG_RUNS, FLAG_HAS_DECOYS, FLAG_HAS_MSI_LOCI, FLAG_HAS_SECTION_CRC32,
    SIDX_MAGIC, SIDX_VERSION, SLOT_HAS_DECOY_BIT, SLOT_MULTI_BIT,
};
