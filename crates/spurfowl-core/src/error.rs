//! Error types for `spurfowl-core`.

use thiserror::Error;

/// Unified error type for all `spurfowl` indexing, alignment, database, and profiling operations.
#[derive(Debug, Error)]
pub enum SpurfowlError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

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

pub type Result<T> = std::result::Result<T, SpurfowlError>;
