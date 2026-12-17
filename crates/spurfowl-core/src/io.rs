//! Streaming FASTQ I/O and pure-Rust BGZF writing re-exported from `genomics-core::io`.

pub use genomics_core::io::bgzf::BgzfWriter;
pub use genomics_core::io::fastq::{
    recommended_pool_capacity, split_lane_paths, FastqReader, PairedFastqReader, PairedQualChunk,
    QualFastqChunk, DEFAULT_CHUNK_SIZE,
};
