//! `spurfowl-core`: pure-Rust (`#![forbid(unsafe_code)]`), single-pass, zero-BAM Whole Exome
//! Sequencing (WES) & targeted DNA panel genomic profiling engine.

#![forbid(unsafe_code)]

pub mod active_region;
pub mod adapter;
pub mod align;
pub mod biomarkers;
pub mod cnv;
pub mod compare;
pub mod dedup;
pub mod error;
pub mod fingerprint;
pub mod index;
pub mod io;
pub mod microbial;
pub mod orf;
pub mod pileup;
pub mod seq;
pub mod sim;
pub mod sann;
pub mod sprof;
pub mod variants;

pub use error::{Result, SpurfowlError};
