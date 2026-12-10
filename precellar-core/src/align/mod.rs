//! Raw fastq processing and alignment module.

mod aligners;
mod fastq;
mod snv;

pub use aligners::{
    Aligner, BurrowsWheelerAligner, MiniBwaIndex, MiniBwaOptions, MiniBwaSR, Minimap2Aligner,
    Minimap2Opts, MultiMap, MultiMapR,
};
#[cfg(feature = "rna")]
pub use aligners::StarAligner;
pub use fastq::{
    extend_fastq_record, AlignmentBatch, AlignmentInput, AlignmentReceiver, AlignmentResult,
    AlignmentRunner,
    AnnotatedFastq, Barcode, BarcodeCorrectionConfig, FastqExecution, FastqPlan, FastqReport,
    ReadMetadata, RunReport,
};
pub use snv::{SNVs, SNV};
