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

pub type Result<T> = std::result::Result<T, SpurfowlError>;
