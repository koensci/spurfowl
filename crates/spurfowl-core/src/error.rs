//! Error types for `spurfowl-core`.

use std::path::Path;
use thiserror::Error;

/// Unified error type for all `spurfowl` indexing, alignment, database, and profiling operations.
#[derive(Debug, Error)]
pub enum SpurfowlError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("I/O error on '{path}': {source}")]
    IoPath {
        path: String,
        #[source]
        source: std::io::Error,
    },

    #[error("Invalid index format: {0}")]
    InvalidIndex(String),

    #[error("Invalid database format: {0}")]
    InvalidDb(String),

    #[error("Parse error: {0}")]
    Parse(String),

    #[error("Invalid configuration: {0}")]
    Config(String),

    #[error("Format / data mismatch: {0}")]
    Mismatch(String),
}

impl SpurfowlError {
    /// Wrap an `std::io::Error` with the offending file path for actionable diagnostics.
    #[inline]
    pub fn io_path(path: impl AsRef<Path>, source: std::io::Error) -> Self {
        Self::IoPath {
            path: path.as_ref().display().to_string(),
            source,
        }
    }
}

impl From<genomics_core::CoreError> for SpurfowlError {
    fn from(e: genomics_core::CoreError) -> Self {
        match e {
            genomics_core::CoreError::Io(io) => Self::Io(io),
            genomics_core::CoreError::IoPath { path, source } => Self::IoPath {
                path: path.display().to_string(),
                source,
            },
            genomics_core::CoreError::InvalidContainer(s) => Self::InvalidIndex(s),
            genomics_core::CoreError::Parse(s) => Self::Parse(s),
            genomics_core::CoreError::InvalidParam(s) => Self::Config(s),
        }
    }
}

impl From<genomics_qc::QcError> for SpurfowlError {
    fn from(e: genomics_qc::QcError) -> Self {
        match e {
            genomics_qc::QcError::Core(c) => Self::from(c),
            genomics_qc::QcError::Io(io) => Self::Io(io),
            genomics_qc::QcError::IoPath { path, source } => Self::IoPath {
                path: path.display().to_string(),
                source,
            },
            genomics_qc::QcError::InvalidFpdb(s) => Self::InvalidDb(s),
            genomics_qc::QcError::InvalidParam(s) => Self::Config(s),
        }
    }
}

impl From<genomics_anno::AnnoError> for SpurfowlError {
    fn from(e: genomics_anno::AnnoError) -> Self {
        match e {
            genomics_anno::AnnoError::Core(c) => Self::from(c),
            genomics_anno::AnnoError::Io(io) => Self::Io(io),
            genomics_anno::AnnoError::IoPath { path, source } => Self::IoPath {
                path: path.display().to_string(),
                source,
            },
            genomics_anno::AnnoError::InvalidAnn(s) => Self::InvalidDb(s),
            genomics_anno::AnnoError::InvalidGtf(s) => Self::Parse(s),
        }
    }
}

pub type Result<T> = std::result::Result<T, SpurfowlError>;
