//! Zero-copy `mmap` `.sidx` v1 padded-target + whole-genome competitive decoy index
//! with exact 1-bit `TargetCoreBitmap`, per-exon `CoreIntervals`, inline single-hit
//! minimizer bucket slots, and embedded `MsiLoci`.

pub mod build;
pub mod format;

pub use build::{
    build_index_from_files, build_index_from_memory, for_each_fasta_chrom, IndexBuildConfig,
    IndexBuildStats, TargetIntervalInput,
};
pub use format::{
    ChromRecord, CoreIntervalRecord, DecoyRecord, IndexHeader, MinBucketEntry, MinimizerLookup,
    MmapIndex, MsiLocusRecord, PackedSeedHit, SectionEntry, SectionTag, StrRef, TargetRecord,
    FLAG_HAS_DECOYS, FLAG_HAS_MSI_LOCI, FLAG_HAS_SECTION_CRC32, SLOT_HAS_DECOY_BIT,
    SLOT_MULTI_BIT, SIDX_MAGIC, SIDX_VERSION,
};
