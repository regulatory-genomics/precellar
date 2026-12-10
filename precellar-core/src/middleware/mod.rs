//! FASTQ processing middleware.

#[cfg(feature = "atac")]
pub mod tfseq;

pub use crate::pipeline::{AnnotatedFastqBatch, FastqStage, MiddlewareQcReport};
