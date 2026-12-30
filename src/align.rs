use crate::aligners::AlignerRef;
use crate::pyseqspec::extract_assays;
use crate::sinks::{
    AlignmentContext, AlignmentSink, BamSink, FragmentsSink, GeneQuantificationSink, NullSink,
};
use crate::ucf::{ScAtacUcfSink, ScRnaUcfSink};
use anyhow::{bail, ensure, Result};
use indicatif::{ProgressBar, ProgressFinish, ProgressStyle};
use precellar::align::{AlignmentBatch, AlignmentReceiver, AlignmentRunner};
use precellar::align::{BarcodeCorrectionConfig, FastqPlan};
use precellar::qc::Metric;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use pyo3::BoundObject;
use seqspec::{AssayType, Modality};
use serde_json::{Map, Value};
use std::collections::HashMap;
use std::time::Duration;
use std::{path::PathBuf, str::FromStr};

pub(crate) fn parse_minimap2_preset(preset: &str) -> Result<minimap2::Preset> {
    Ok(match preset.to_lowercase().as_str() {
        "map-ont" => minimap2::Preset::MapOnt,
        "map-pb" => minimap2::Preset::MapPb,
        "map-hifi" => minimap2::Preset::MapHifi,
        "lr:hq" => minimap2::Preset::LrHq,
        "splice" => minimap2::Preset::Splice,
        "splice:hq" => minimap2::Preset::SpliceHq,
        "splice:sr" => minimap2::Preset::SpliceSr,
        "asm5" => minimap2::Preset::Asm5,
        "asm10" => minimap2::Preset::Asm10,
        "asm20" => minimap2::Preset::Asm20,
        "short" => minimap2::Preset::Short,
        "sr" => minimap2::Preset::Sr,
        "ava-pb" => minimap2::Preset::AvaPb,
        "ava-ont" => minimap2::Preset::AvaOnt,
        _ => bail!(
            "Invalid preset '{}'. Valid presets: map-ont, map-pb, map-hifi, lr:hq, splice, splice:hq, splice:sr, asm5, asm10, asm20, short, sr, ava-pb, ava-ont",
            preset,
        ),
    })
}

fn parse_sequencing_type(sequencing_type: &str) -> Result<AssayType> {
    match sequencing_type.to_ascii_lowercase().as_str() {
        "short-read" => Ok(AssayType::ShortRead),
        "long-read" => Ok(AssayType::LongRead),
        _ => bail!(
            "Invalid sequencing_type '{}'. Expected 'short-read' or 'long-read'",
            sequencing_type
        ),
    }
}

/// A reusable configuration for reading and annotating assay FASTQs.
///
/// Use this builder to configure the input assay, modality, barcode correction,
/// and optional middleware before attaching an aligner with
/// [`FastqPipeline::align_with`]. The constructor does not open FASTQ files.
/// Processing starts only when a terminal method on the returned
/// [`AlignmentJob`] is called.
///
/// Anti-Patterns
/// -------------
/// - Do not pass an aligner to the constructor. Attach it with `align_with`.
/// - Do not put fragment-only options such as `shift_left` here. Pass them to
///   `precellar.sinks.FragmentsSink`.
/// - Do not expect this object to execute a workflow by itself. Select one
///   terminal output after calling `align_with`.
#[pyclass]
pub struct FastqPipeline {
    assays: Vec<seqspec::Assay>,
    modality: Modality,
    sequencing_type: Option<AssayType>,
    barcode_config: BarcodeCorrectionConfig,
    middleware: Option<Py<PyAny>>,
    max_reads: Option<usize>,
}

#[pymethods]
impl FastqPipeline {
    /// Create a lazy FASTQ pipeline from an assay object, assay path, or list.
    ///
    /// Parameters
    /// ----------
    /// assay : precellar.Assay | pathlib.Path | str | list
    ///     A seqspec assay object, a path to a seqspec file, or a list of
    ///     assays. Assays are processed in the supplied order.
    /// modality : str, optional
    ///     Modality to annotate, such as `"rna"` or `"atac"`. If omitted,
    ///     use the modality declared by the first assay.
    ///
    /// Returns
    /// -------
    /// FastqPipeline
    ///     A lazy configuration object that can be further configured.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the assay list is empty or the modality is invalid.
    ///
    /// Examples
    /// --------
    /// The following complete script creates a pipeline and selects the
    /// modality explicitly before attaching an aligner:
    ///
    ///     import precellar
    ///
    ///     assay = precellar.Assay("assay.yaml")
    ///     assay.update_read("R1", fastq="R1.fastq.gz")
    ///     assay.update_read("R2", fastq="R2.fastq.gz")
    ///     pipeline = precellar.FastqPipeline(assay, modality="atac")
    ///     job = pipeline.align_with(
    ///         precellar.aligners.BwaMem2("/references/GRCh38"),
    ///         num_threads=4,
    ///     )
    ///     report = job.run_sink(precellar.sinks.BamSink("aligned.bam"))
    #[new]
    #[pyo3(signature = (assay, *, modality=None))]
    pub fn new(assay: Bound<'_, PyAny>, modality: Option<&str>) -> Result<Self> {
        let assays = extract_assays(assay)?;
        if assays.is_empty() {
            bail!("assay must contain at least one assay");
        }
        let modality = match modality {
            Some(modality) => Modality::from_str(modality)?,
            None => {
                let modality = assays[0].modality()?;
                log::info!("Using default modality: {}", modality);
                modality
            }
        };
        Ok(Self {
            assays,
            modality,
            sequencing_type: None,
            barcode_config: BarcodeCorrectionConfig {
                confidence_threshold: 0.9,
                max_mismatch: 1,
            },
            middleware: None,
            max_reads: None,
        })
    }

    /// Configure standard barcode correction for FASTQ annotation.
    ///
    /// Parameters
    /// ----------
    /// confidence_threshold : float, keyword-only, default=0.9
    ///     Minimum confidence required to accept a barcode correction.
    /// max_mismatch : int, keyword-only, default=1
    ///     Maximum number of barcode mismatches considered during correction.
    ///
    /// Returns
    /// -------
    /// FastqPipeline
    ///     The same pipeline object, allowing method chaining.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `confidence_threshold` is not finite or is outside `[0, 1]`.
    ///
    /// Anti-Patterns
    /// -------------
    /// - Do not use this method to configure TFseq floating barcodes. Use
    ///   `with_middleware` for floating-barcode extraction.
    ///
    /// Examples
    /// --------
    ///     import precellar
    ///
    ///     assay = precellar.Assay("assay.yaml")
    ///     assay.update_read("R1", fastq="R1.fastq.gz")
    ///     assay.update_read("R2", fastq="R2.fastq.gz")
    ///     job = (
    ///         precellar.FastqPipeline(assay, modality="rna")
    ///         .with_barcode_correction(
    ///             confidence_threshold=0.95,
    ///             max_mismatch=1,
    ///         )
    ///         .align_with(precellar.aligners.Star("/references/STAR"))
    ///     )
    ///     report = job.run_sink(
    ///         precellar.sinks.GeneQuantificationSink(
    ///             "matrix.h5ad", strandedness="reverse"
    ///         )
    ///     )
    #[pyo3(signature = (*, confidence_threshold=0.9, max_mismatch=1))]
    pub fn with_barcode_correction<'py>(
        mut slf: PyRefMut<'py, Self>,
        confidence_threshold: f64,
        max_mismatch: usize,
    ) -> Result<PyRefMut<'py, Self>> {
        if !confidence_threshold.is_finite() || !(0.0..=1.0).contains(&confidence_threshold) {
            bail!("confidence_threshold must be finite and between zero and one");
        }
        slf.barcode_config = BarcodeCorrectionConfig {
            confidence_threshold,
            max_mismatch,
        };
        Ok(slf)
    }

    /// Select the sequencing technology used for FASTQ annotation.
    ///
    /// Parameters
    /// ----------
    /// sequencing_type : str
    ///     Either ``"short-read"`` or ``"long-read"``. If omitted, the
    ///     annotation workflow samples the configured FASTQ input at runtime.
    ///
    /// Returns
    /// -------
    /// FastqPipeline
    ///     The same pipeline object, allowing method chaining.
    #[pyo3(signature = (sequencing_type))]
    pub fn with_sequencing_type<'py>(
        mut slf: PyRefMut<'py, Self>,
        sequencing_type: &str,
    ) -> Result<PyRefMut<'py, Self>> {
        slf.sequencing_type = Some(parse_sequencing_type(sequencing_type)?);
        Ok(slf)
    }

    /// Limit the pipeline to at most `max_reads` records (useful for trial runs).
    ///
    /// Parameters
    /// ----------
    /// max_reads : int
    ///     Maximum number of records to process. Must be greater than zero.
    ///
    /// Returns
    /// -------
    /// FastqPipeline
    ///     The same pipeline object, allowing method chaining.
    #[pyo3(signature = (max_reads))]
    pub fn with_max_reads<'py>(
        mut slf: PyRefMut<'py, Self>,
        max_reads: usize,
    ) -> Result<PyRefMut<'py, Self>> {
        if max_reads == 0 {
            bail!("max_reads must be greater than zero");
        }
        slf.max_reads = Some(max_reads);
        Ok(slf)
    }

    /// Preview FASTQ slicing, barcode extraction, and QC without running an aligner.
    ///
    /// Processes up to `max_reads` records using the configured seqspec,
    /// barcode correction settings, and optional middleware, returning
    /// summary metrics and sample extracted slices.
    ///
    /// Parameters
    /// ----------
    /// max_reads : int, keyword-only, default=2000
    ///     Maximum number of records to process.
    /// num_examples : int, keyword-only, default=10
    ///     Maximum number of extracted record examples to include.
    /// correct_barcode : bool, keyword-only, default=True
    ///     Whether to run barcode correction against the configured whitelist.
    /// num_threads : int, keyword-only, default=4
    ///     Number of threads used for FASTQ processing.
    ///
    /// Returns
    /// -------
    /// dict
    ///     Summary dictionary with `num_reads`, `is_long_read`, `is_paired_end`,
    ///     `frac_valid_barcode`, `num_unique_barcodes`, `top1_barcode_frac`,
    ///     `top_barcode`, `frac_with_umi`, `fastq`, optional `long_read`,
    ///     and `examples`.
    #[pyo3(
        signature = (*, max_reads=2000, num_examples=10, correct_barcode=true, num_threads=4),
        text_signature = "($self, *, max_reads=2000, num_examples=10, correct_barcode=True, num_threads=4)",
    )]
    pub fn preview<'py>(
        slf: PyRef<'_, Self>,
        py: Python<'py>,
        max_reads: usize,
        num_examples: usize,
        correct_barcode: bool,
        num_threads: u16,
    ) -> Result<Bound<'py, PyDict>> {
        if max_reads == 0 {
            bail!("max_reads must be greater than zero");
        }
        if num_threads == 0 {
            bail!("num_threads must be greater than zero");
        }

        let mut plan = FastqPlan::new(slf.assays.clone(), slf.modality)
            .with_barcode_config(slf.barcode_config.clone())
            .with_max_reads(max_reads);
        if let Some(sequencing_type) = slf.sequencing_type {
            plan = plan.with_sequencing_type(sequencing_type);
        }
        if let Some(middleware) = slf.middleware.as_ref() {
            let middleware = middleware
                .bind(py)
                .extract::<PyRef<'_, crate::middleware::FloatingBarcodeStage>>()
                .map_err(|_| {
                    anyhow::anyhow!(
                        "middleware must be a precellar.middleware.tfseq.FloatingBarcodeStage"
                    )
                })?;
            plan = middleware.configure_plan(plan, num_threads as usize)?;
        }

        let (
            is_long_read,
            is_paired_end,
            num_reads,
            num_valid_barcode,
            num_with_umi,
            barcode_counts,
            report,
            examples,
        ) = precellar::threads::with_threads(num_threads as usize, || -> Result<_> {
            let mut execution =
                plan.build(correct_barcode, max_reads.saturating_mul(512).max(1))?;
            let is_long_read = execution.is_long_read();
            let is_paired_end = execution.is_paired_end();

            let mut num_reads = 0usize;
            let mut num_valid_barcode = 0usize;
            let mut num_with_umi = 0usize;
            let mut barcode_counts: HashMap<Vec<u8>, usize> = HashMap::new();
            let examples = pyo3::types::PyList::empty(py);

            while let Some(batch) = execution.next_batch()? {
                py.check_signals()?;
                for rec in batch {
                    num_reads += 1;
                    let valid_bc = rec
                        .barcode
                        .as_ref()
                        .and_then(|bc| {
                            if correct_barcode {
                                bc.corrected.as_deref()
                            } else {
                                Some(bc.raw.sequence())
                            }
                        })
                        .filter(|s| !s.is_empty());
                    if let Some(bc_seq) = valid_bc {
                        num_valid_barcode += 1;
                        *barcode_counts.entry(bc_seq.to_vec()).or_insert(0) += 1;
                    }
                    if rec.umi.is_some() {
                        num_with_umi += 1;
                    }
                    if examples.len() < num_examples {
                        let item = PyDict::new(py);
                        match &rec.barcode {
                            Some(bc) => {
                                item.set_item(
                                    "barcode_raw",
                                    String::from_utf8_lossy(bc.raw.sequence()).as_ref(),
                                )?;
                                item.set_item(
                                    "barcode_corrected",
                                    bc.corrected
                                        .as_deref()
                                        .map(|b| String::from_utf8_lossy(b).into_owned()),
                                )?;
                            }
                            None => {
                                item.set_item("barcode_raw", py.None())?;
                                item.set_item("barcode_corrected", py.None())?;
                            }
                        }
                        item.set_item(
                            "umi",
                            rec.umi
                                .as_ref()
                                .map(|u| String::from_utf8_lossy(u.sequence()).into_owned()),
                        )?;
                        for (label, r) in [("read1", &rec.read1), ("read2", &rec.read2)] {
                            match r {
                                Some(fq) => {
                                    let seq = fq.sequence();
                                    let prefix = &seq[..seq.len().min(40)];
                                    item.set_item(format!("{label}_len"), seq.len())?;
                                    item.set_item(
                                        format!("{label}_prefix"),
                                        String::from_utf8_lossy(prefix).as_ref(),
                                    )?;
                                }
                                None => {
                                    item.set_item(format!("{label}_len"), py.None())?;
                                    item.set_item(format!("{label}_prefix"), py.None())?;
                                }
                            }
                        }
                        examples.append(item)?;
                    }
                }
            }
            let report = execution.finish()?;
            Ok((
                is_long_read,
                is_paired_end,
                num_reads,
                num_valid_barcode,
                num_with_umi,
                barcode_counts,
                report,
                examples,
            ))
        })??;

        let (num_unique_barcodes, top1_barcode_frac, top_barcode) =
            summarize_barcode_diversity(&barcode_counts, num_valid_barcode);

        let out = PyDict::new(py);
        out.set_item("num_reads", num_reads)?;
        out.set_item("is_long_read", is_long_read)?;
        out.set_item("is_paired_end", is_paired_end)?;
        // Long-read mode drops failed barcode extractions before yielding batches,
        // so use input_records as the denominator to reflect true extraction rate.
        let bc_denom = if is_long_read {
            report.fastq.input_records() as usize
        } else {
            num_reads
        };
        let frac_bc = if bc_denom > 0 {
            num_valid_barcode as f64 / bc_denom as f64
        } else {
            0.0
        };
        let frac_umi = if bc_denom > 0 {
            num_with_umi as f64 / bc_denom as f64
        } else {
            0.0
        };
        out.set_item("frac_valid_barcode", (frac_bc * 10000.0).round() / 10000.0)?;
        out.set_item("num_unique_barcodes", num_unique_barcodes)?;
        out.set_item("top1_barcode_frac", top1_barcode_frac)?;
        out.set_item("top_barcode", top_barcode)?;
        out.set_item("frac_with_umi", (frac_umi * 10000.0).round() / 10000.0)?;
        out.set_item("fastq", value_into_pyobject(report.fastq.to_json(), py))?;
        if let Some(lr) = report.long_read {
            out.set_item("long_read", value_into_pyobject(lr.to_json(), py))?;
        }
        for mw in report.middleware {
            out.set_item(mw.name, value_into_pyobject(mw.metrics, py))?;
        }
        out.set_item("examples", examples)?;
        Ok(out)
    }

    /// Add Rust-backed TFseq floating-barcode middleware.
    ///
    /// Parameters
    /// ----------
    /// middleware : precellar.middleware.tfseq.FloatingBarcodeStage
    ///     Middleware configured with floating-barcode templates and a barcode
    ///     table.
    ///
    /// Returns
    /// -------
    /// FastqPipeline
    ///     The same pipeline object, allowing method chaining.
    ///
    /// Raises
    /// ------
    /// TypeError
    ///     If `middleware` is not a `FloatingBarcodeStage`.
    ///
    /// Anti-Patterns
    /// -------------
    /// - Do not pass a generic Python callable. Middleware must be the Rust
    ///   `FloatingBarcodeStage` object.
    /// - Do not call a terminal output method on the middleware object. Attach
    ///   it here, then terminate the returned alignment job.
    ///
    /// Examples
    /// --------
    ///     import precellar
    ///
    ///     assay = precellar.Assay("assay.yaml")
    ///     assay.update_read("R1", fastq="R1.fastq.gz")
    ///     assay.update_read("R2", fastq="R2.fastq.gz")
    ///     floating = precellar.middleware.tfseq.FloatingBarcodeStage(
    ///         output="floating.tsv.gz",
    ///         barcode_table="barcodes.tsv",
    ///         flanks=["ACGT", "TGCA", "GACT"],
    ///     )
    ///     job = (
    ///         precellar.FastqPipeline(assay, modality="rna")
    ///         .with_middleware(floating)
    ///         .align_with(precellar.aligners.Star("/references/STAR"))
    ///     )
    ///     report = job.run_sink(
    ///         precellar.sinks.GeneQuantificationSink(
    ///             "matrix.h5ad", strandedness="reverse"
    ///         )
    ///     )
    pub fn with_middleware<'py>(
        mut slf: PyRefMut<'py, Self>,
        middleware: Bound<'py, PyAny>,
    ) -> Result<PyRefMut<'py, Self>> {
        middleware
            .extract::<PyRef<'_, crate::middleware::FloatingBarcodeStage>>()
            .map_err(|_| {
                anyhow::anyhow!(
                    "middleware must be a precellar.middleware.tfseq.FloatingBarcodeStage"
                )
            })?;
        slf.middleware = Some(middleware.unbind());
        Ok(slf)
    }

    /// Attach an aligner and create a lazy, one-shot alignment job.
    ///
    /// Parameters
    /// ----------
    /// aligner : precellar.aligners.Star | BwaMem2 | MiniBwa | Minimap2
    ///     Configured aligner object.
    /// num_threads : int, keyword-only, default=8
    ///     Number of threads used for FASTQ processing, alignment, and the
    ///     output sink.
    /// chunk_size : int, keyword-only, default=10000000
    ///     Approximate number of bases per synchronized FASTQ batch per thread.
    /// mito_dna : list[str], keyword-only, default=["chrM", "M"]
    ///     Reference names treated as mitochondrial DNA for alignment QC.
    /// temp_dir : pathlib.Path | str, optional
    ///     Temporary directory used by fragment and quantification consumers.
    ///
    /// Returns
    /// -------
    /// AlignmentJob
    ///     A job that must be consumed by exactly one terminal output method.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `num_threads` or `chunk_size` is zero.
    /// TypeError
    ///     If the object is not a supported aligner. The check is performed
    ///     when the terminal operation begins because the job is lazy.
    ///
    /// Anti-Patterns
    /// -------------
    /// - Do not call `run_sink` twice on the same job. A job is one-shot.
    /// - Do not pass `shift_left`, `shift_right`, or `strandedness` here. Those
    ///   options belong to their terminal consumers.
    ///
    /// Examples
    /// --------
    ///     import precellar
    ///
    ///     assay = precellar.Assay("assay.yaml")
    ///     assay.update_read("R1", fastq="R1.fastq.gz")
    ///     assay.update_read("R2", fastq="R2.fastq.gz")
    ///     pipeline = precellar.FastqPipeline(assay, modality="atac")
    ///     job = pipeline.align_with(
    ///         precellar.aligners.BwaMem2("/references/GRCh38"),
    ///         num_threads=8,
    ///         chunk_size=10_000_000,
    ///     )
    ///     report = job.run_sink(
    ///         precellar.sinks.FragmentsSink("fragments.tsv.gz")
    ///     )
    #[pyo3(signature = (
        aligner, *, num_threads=8, chunk_size=10000000,
        mito_dna=vec!["chrM".to_owned(), "M".to_owned()], temp_dir=None
    ))]
    pub fn align_with(
        slf: PyRef<'_, Self>,
        py: Python<'_>,
        aligner: Bound<'_, PyAny>,
        num_threads: u16,
        chunk_size: usize,
        mito_dna: Vec<String>,
        temp_dir: Option<PathBuf>,
    ) -> Result<AlignmentJob> {
        if num_threads == 0 {
            bail!("num_threads must be greater than zero");
        }
        if chunk_size == 0 {
            bail!("chunk_size must be greater than zero");
        }
        Ok(AlignmentJob {
            state: Some(AlignmentJobState {
                assays: slf.assays.clone(),
                modality: slf.modality,
                sequencing_type: slf.sequencing_type,
                barcode_config: slf.barcode_config.clone(),
                middleware: slf
                    .middleware
                    .as_ref()
                    .map(|middleware| middleware.clone_ref(py)),
                max_reads: slf.max_reads,
                aligner: aligner.unbind(),
                num_threads,
                chunk_size,
                mito_dna,
                temp_dir,
            }),
        })
    }
}

/// A lazy, one-shot alignment workflow.
///
/// Call [`AlignmentJob::run_sink`] with one sink from `precellar.sinks` to
/// execute the workflow. The active core stream is created only after a sink
/// is selected.
///
/// Anti-Patterns
/// -------------
/// - Do not reuse a job after a terminal method returns. Create another job
///   from the `FastqPipeline` when a second output is required.
/// - Do not expect `run_sink` to return alignment records. It returns a QC
///   dictionary after the selected sink consumes the output.
#[pyclass]
pub struct AlignmentJob {
    state: Option<AlignmentJobState>,
}

fn source_paths(assays: &[seqspec::Assay]) -> Vec<String> {
    let mut paths = Vec::new();
    for assay in assays {
        for read in assay.sequence_spec.values() {
            for file in read.files.iter().flatten() {
                if !paths.contains(&file.url) {
                    paths.push(file.url.clone());
                }
            }
        }
    }
    paths
}

struct AlignmentJobState {
    assays: Vec<seqspec::Assay>,
    modality: Modality,
    sequencing_type: Option<AssayType>,
    barcode_config: BarcodeCorrectionConfig,
    middleware: Option<Py<PyAny>>,
    max_reads: Option<usize>,
    aligner: Py<PyAny>,
    num_threads: u16,
    chunk_size: usize,
    mito_dna: Vec<String>,
    temp_dir: Option<PathBuf>,
}

#[pymethods]
impl AlignmentJob {
    /// Run one configured output sink and return the complete QC report.
    ///
    /// Parameters
    /// ----------
    /// sink : precellar.sinks.NullSink | precellar.sinks.BamSink | precellar.sinks.FragmentsSink | precellar.sinks.GeneQuantificationSink
    ///     Configured output sink.
    ///
    /// Returns
    /// -------
    /// dict
    ///     QC sections for FASTQ annotation, alignment, and the selected sink.
    ///
    /// Raises
    /// ------
    /// RuntimeError
    ///     If the job has already been consumed.
    /// TypeError
    ///     If `sink` is not a supported sink type.
    ///
    /// Anti-Patterns
    /// -------------
    /// - Do not pass an output path directly. Configure it on the sink.
    /// - Do not call `run_sink` twice on the same job.
    ///
    /// Examples
    /// --------
    ///     import precellar
    ///
    ///     assay = precellar.Assay("assay.yaml")
    ///     assay.update_read("R1", fastq="R1.fastq.gz")
    ///     assay.update_read("R2", fastq="R2.fastq.gz")
    ///     job = precellar.FastqPipeline(assay, modality="rna").align_with(
    ///         precellar.aligners.Star("/references/STAR")
    ///     )
    ///     report = job.run_sink(
    ///         precellar.sinks.BamSink("aligned.bam")
    ///     )
    pub fn run_sink<'py>(&mut self, py: Python<'py>, sink: Bound<'py, PyAny>) -> Result<Py<PyAny>> {
        if let Ok(sink) = sink.extract::<PyRef<'_, NullSink>>() {
            return self.take_state()?.run_sink(py, &*sink);
        }
        if let Ok(sink) = sink.extract::<PyRef<'_, BamSink>>() {
            return self.take_state()?.run_sink(py, &*sink);
        }
        if let Ok(sink) = sink.extract::<PyRef<'_, FragmentsSink>>() {
            return self.take_state()?.run_sink(py, &*sink);
        }
        if let Ok(sink) = sink.extract::<PyRef<'_, GeneQuantificationSink>>() {
            if sink.spatial_layout().is_some() {
                ensure!(
                    !sink.output.try_exists()?,
                    "spatial output already exists: {}",
                    sink.output.display()
                );
                ensure!(
                    std::fs::symlink_metadata(&sink.output).is_err(),
                    "spatial output already exists"
                );
                let parent = sink
                    .output
                    .parent()
                    .filter(|p| !p.as_os_str().is_empty())
                    .unwrap_or(std::path::Path::new("."));
                let temp = tempfile::NamedTempFile::new_in(parent)?;
                let mut temporary = (*sink).clone();
                temporary.output = temp.path().to_owned();
                let report = self.take_state()?.run_sink(py, &temporary)?;
                temp.persist_noclobber(&sink.output)?;
                return Ok(report);
            }
            return self.take_state()?.run_sink(py, &*sink);
        }
        if let Ok(sink) = sink.extract::<PyRef<'_, ScAtacUcfSink>>() {
            return self.take_state()?.run_sink(py, &*sink);
        }
        if let Ok(sink) = sink.extract::<PyRef<'_, ScRnaUcfSink>>() {
            return self.take_state()?.run_sink(py, &*sink);
        }
        Err(pyo3::exceptions::PyTypeError::new_err(
            "sink must be precellar.sinks.NullSink, precellar.sinks.BamSink, precellar.sinks.FragmentsSink, precellar.sinks.GeneQuantificationSink, precellar.sinks.ScAtacUcfSink, or precellar.sinks.ScRnaUcfSink",
        )
        .into())
    }
}

impl AlignmentJob {
    fn take_state(&mut self) -> Result<AlignmentJobState> {
        self.state
            .take()
            .ok_or_else(|| anyhow::anyhow!("this alignment job has already been consumed"))
    }
}

impl AlignmentJobState {
    /// Runs the job with every parallel stage capped at `num_threads` threads.
    fn run_sink<'py, S: AlignmentSink>(self, py: Python<'py>, sink: &S) -> Result<Py<PyAny>> {
        let num_threads = self.num_threads as usize;
        precellar::threads::with_threads(num_threads, || self.run_sink_inner(py, sink))?
    }

    fn run_sink_inner<'py, S: AlignmentSink>(self, py: Python<'py>, sink: &S) -> Result<Py<PyAny>> {
        let layout = sink.spatial_layout().cloned();
        ensure!((self.modality == Modality::Spatial) == layout.is_some(),
            "spatial modality requires a GeneQuantificationSink with layout; layout requires spatial modality");
        let mut spatial_provenance = if layout.is_some() {
            ensure!(
                self.assays.len() == 1,
                "spatial processing requires exactly one assay (one section)"
            );
            ensure!(
                self.middleware.is_none(),
                "spatial processing cannot be combined with TFseq middleware"
            );
            ensure!(
                self.sequencing_type != Some(AssayType::LongRead),
                "spatial processing supports short-read assays only"
            );
            precellar::spatial::validate_assay(&self.assays[0])?;
            let source_paths: Vec<_> = self.assays[0]
                .sequence_spec
                .values()
                .flat_map(|read| read.files.iter().flatten())
                .map(|file| &file.url)
                .collect();
            Some(serde_json::json!({
                "precellar_version": env!("CARGO_PKG_VERSION"),
                "assay": self.assays[0],
                "sample_id": self.assays[0].assay_id,
                "source_paths": source_paths,
                "working_directory": std::env::current_dir()?,
                "annotation_source": format!("{:?}", sink.annotation_source()),
                "star_aligner_revision": "ff62b1d7d6ccbade4396398960ffcb1eb3d629e7",
            }))
        } else {
            None
        };
        let strandedness = sink.strandedness(&self.assays, self.modality)?;
        let mut aligner = AlignerRef::try_from(self.aligner.bind(py).clone())?;
        if let Some(provenance) = &mut spatial_provenance {
            provenance["strandedness"] = serde_json::to_value(strandedness)?;
            provenance["aligner"] = self.aligner.bind(py).get_type().name()?.to_string().into();
            provenance["reference_index"] = match &aligner {
                AlignerRef::STAR(star) => star.1.to_string_lossy().into_owned().into(),
                _ => Value::Null,
            };
        }
        let spatial_provenance = spatial_provenance
            .map(|p| serde_json::to_string(&p))
            .transpose()?;
        let header = aligner.header();
        let transcript_annotator = if sink.needs_transcriptome() {
            let opts = sink.tx_align_opts();
            match sink.annotation_source() {
                Some(source) => Some(source.load(header.clone(), strandedness)?.with_opts(opts)),
                // No explicit source: STAR carries its own annotation, other
                // aligners have none and fail when the sink asks for it.
                None => aligner
                    .transcript_annotator(strandedness)?
                    .map(|annotator| annotator.with_opts(opts)),
            }
        } else {
            None
        };

        precellar::ucf::prepare_temp_dir(self.temp_dir.as_deref())?;
        let sample_id = sink.sample_id(&self.assays)?.unwrap_or_default();
        let source_paths = source_paths(&self.assays);
        let mut plan =
            FastqPlan::new(self.assays, self.modality).with_barcode_config(self.barcode_config);
        if let Some(sequencing_type) = self.sequencing_type {
            plan = plan.with_sequencing_type(sequencing_type);
        }
        if let Some(max_reads) = self.max_reads {
            plan = plan.with_max_reads(max_reads);
        }
        if let Some(layout) = layout {
            plan = plan.with_stage(precellar::spatial::SpatialBarcodeStage::new(layout));
        }
        if let Some(middleware) = self.middleware {
            let middleware = middleware
                .bind(py)
                .extract::<PyRef<'_, crate::middleware::FloatingBarcodeStage>>()
                .map_err(|_| {
                    anyhow::anyhow!(
                        "middleware must be a precellar.middleware.tfseq.FloatingBarcodeStage"
                    )
                })?;
            plan = middleware.configure_plan(plan, self.num_threads as usize)?;
        }

        let mut execution = plan.build(true, self.num_threads as usize * self.chunk_size)?;
        if sink.capture_ends() {
            execution.capture_ends()?;
        }
        log::info!(
            "Aligning {} reads to reference genome ...",
            execution.read_summary()
        );
        // The producer thread aligns batch N+1 while the sink consumes batch N.
        // It gets the Rust aligner; the Python object stays on this thread.
        let runner = AlignmentRunner::new(aligner.inner_mut(), self.num_threads)
            .with_mito_dna(self.mito_dna.iter().cloned());
        let mut context = AlignmentContext {
            num_threads: self.num_threads,
            mito_dna: self.mito_dna,
            temp_dir: self.temp_dir,
            transcript_annotator,
            spatial_provenance,
            sample_id,
            source_paths,
        };
        let (output_qc, report) = runner.run(execution, |receiver| {
            let mut alignments = AlignProgressBar::new(receiver);
            sink.consume(py, &header, &mut alignments, &mut context)
        });
        // A sink error comes first: it also stops the producer early.
        let output_qc = output_qc?;
        let report = report?;
        let report = assemble_report(
            report,
            output_qc.map(|report| (report.name, report.metrics)),
        );
        precellar::timing::flush();
        Ok(value_into_pyobject(report, py).unbind())
    }
}

pub(crate) struct AlignProgressBar<'a> {
    pb: ProgressBar,
    alignments: &'a mut AlignmentReceiver,
}

impl<'a> AlignProgressBar<'a> {
    fn new(alignments: &'a mut AlignmentReceiver) -> Self {
        let pb = alignment_progress_bar(alignments.num_records() as u64);
        Self {
            pb: pb.with_finish(ProgressFinish::Abandon),
            alignments,
        }
    }
}

fn alignment_progress_bar(num_records: u64) -> ProgressBar {
    if num_records == 0 {
        let pb = ProgressBar::new_spinner();
        pb.set_style(
            ProgressStyle::with_template(
                "{spinner:.cyan} {human_pos} reads processed [{elapsed}, {per_sec}]",
            )
            .unwrap(),
        );
        pb.enable_steady_tick(Duration::from_millis(100));
        pb
    } else {
        let pb = ProgressBar::new(num_records);
        pb.set_style(
            ProgressStyle::with_template(
                "{percent}%|{wide_bar:.cyan/blue}| {human_pos:>}/{human_len:} [{elapsed}<{eta}, {per_sec}]",
            )
            .unwrap(),
        );
        pb
    }
}

impl Iterator for AlignProgressBar<'_> {
    type Item = AlignmentBatch;

    fn next(&mut self) -> Option<Self::Item> {
        let item = self.alignments.next();
        self.pb.set_position(self.alignments.num_processed() as u64);
        item
    }
}

fn assemble_report(
    report: precellar::align::RunReport,
    output_qc: Option<(String, Value)>,
) -> Value {
    let funnel = build_funnel(&report, output_qc.as_ref());
    let mut qc_metrics = Map::new();
    qc_metrics.insert("funnel".to_owned(), funnel);
    if let Some((name, metrics)) = output_qc {
        qc_metrics.insert(name, metrics);
    }
    for middleware in report.fastq.middleware {
        qc_metrics.insert(middleware.name, middleware.metrics);
    }
    if let Some(long_read) = report.fastq.long_read {
        qc_metrics.insert("long_read".to_owned(), long_read.to_json());
    }
    qc_metrics.insert("fastq".to_owned(), report.fastq.fastq.to_json());
    qc_metrics.insert("alignment".to_owned(), report.alignment.to_json());
    Value::Object(qc_metrics)
}

fn build_funnel(
    report: &precellar::align::RunReport,
    output_qc: Option<&(String, Value)>,
) -> Value {
    let paired = report.fastq.paired_end || report.alignment.sequenced_pairs() > 0;
    let unit = if paired { "read_pairs" } else { "reads" };
    let is_gene_quant = output_qc
        .map(|(name, _)| name == "gene_quantification")
        .unwrap_or(false);
    let input = {
        let fq_in = report.fastq.fastq.input_records();
        if fq_in > 0 {
            fq_in
        } else if paired {
            report.alignment.sequenced_pairs()
        } else {
            report.alignment.sequenced_reads()
        }
    };
    let mut stages: Vec<(&str, u64)> = vec![("input", input)];
    if report.fastq.fastq.input_records() > 0 {
        stages.push(("passed_fastq", report.fastq.fastq.passed_records()));
    }
    if let Some(mw_count) = report.fastq.post_middleware_records {
        stages.push(("passed_middleware", mw_count));
    }
    if paired {
        stages.push(("valid_barcode", report.alignment.valid_barcode_pairs()));
        if !is_gene_quant {
            stages.push((
                "properly_paired",
                report.alignment.properly_paired_barcoded(),
            ));
        }
    } else {
        stages.push(("valid_barcode", report.alignment.valid_barcode_reads()));
        stages.push(("mapped", report.alignment.mapped_barcoded_reads()));
        if !is_gene_quant {
            stages.push((
                "confidently_mapped",
                report.alignment.confidently_mapped_reads(),
            ));
        }
    }
    if let Some((name, metrics)) = output_qc {
        if name == "gene_quantification" {
            if let Some(n) = metrics.get("num_transcriptomic").and_then(Value::as_u64) {
                stages.push(("transcriptomic", n));
            }
            if let Some(n) = metrics
                .get("quantification")
                .and_then(|q| q.get("num_unique_umi"))
                .and_then(Value::as_u64)
            {
                stages.push(("unique_umi", n));
            }
        } else if name == "fragment" {
            if let Some(n) = metrics.get("total_fragments").and_then(Value::as_u64) {
                stages.push(("valid_fragments", n));
            }
            if let Some(n) = metrics.get("num_unique_fragments").and_then(Value::as_u64) {
                stages.push(("unique_fragments", n));
            }
        }
    }

    let safe = |num: u64, den: u64| -> f64 {
        if den == 0 {
            0.0
        } else {
            num as f64 / den as f64
        }
    };

    let mut prev = input;
    let stage_values: Vec<Value> = stages
        .into_iter()
        .map(|(name, count)| {
            let entry = serde_json::json!({
                "stage": name,
                "count": count,
                "frac_of_input": safe(count, input),
                "frac_of_prev": safe(count, prev),
            });
            prev = count;
            entry
        })
        .collect();

    serde_json::json!({
        "unit": unit,
        "input_count": input,
        "stages": stage_values,
    })
}

fn summarize_barcode_diversity(
    counts: &HashMap<Vec<u8>, usize>,
    total_valid: usize,
) -> (usize, f64, Option<String>) {
    let num_unique = counts.len();
    if total_valid == 0 || num_unique == 0 {
        return (0, 0.0, None);
    }
    let best = counts
        .iter()
        .max_by(|(k1, c1), (k2, c2)| c1.cmp(c2).then_with(|| k2.cmp(k1)));
    match best {
        Some((seq, &max_count)) => {
            let frac = ((max_count as f64 / total_valid as f64) * 10000.0).round() / 10000.0;
            (
                num_unique,
                frac,
                Some(String::from_utf8_lossy(seq).into_owned()),
            )
        }
        None => (0, 0.0, None),
    }
}

fn value_into_pyobject<'py>(val: Value, py: Python<'py>) -> Bound<'py, PyAny> {
    match val {
        Value::Null => py.None().into_bound(py),
        Value::Bool(value) => pyo3::types::PyBool::new(py, value)
            .into_pyobject(py)
            .unwrap()
            .into_bound()
            .into_any(),
        Value::Number(number) => {
            if let Some(value) = number.as_i64() {
                value.into_pyobject(py).unwrap().into_any()
            } else if let Some(value) = number.as_u64() {
                value.into_pyobject(py).unwrap().into_any()
            } else if let Some(value) = number.as_f64() {
                value.into_pyobject(py).unwrap().into_any()
            } else {
                panic!("invalid number type")
            }
        }
        Value::String(value) => value.into_pyobject(py).unwrap().into_any(),
        Value::Array(values) => {
            let list = pyo3::types::PyList::empty(py);
            for value in values {
                list.append(value_into_pyobject(value, py)).unwrap();
            }
            list.into_any()
        }
        Value::Object(values) => {
            let dict = PyDict::new(py);
            for (key, value) in values {
                dict.set_item(key, value_into_pyobject(value, py)).unwrap();
            }
            dict.into_any()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use precellar::align::{FastqReport, RunReport};
    use precellar::qc::{QcAlign, QcFastq, QcLongRead};

    #[test]
    fn test_unknown_total_uses_spinner() {
        let spinner = alignment_progress_bar(0);
        assert_eq!(spinner.length(), None);
        spinner.finish_and_clear();

        let bounded = alignment_progress_bar(10);
        assert_eq!(bounded.length(), Some(10));
        bounded.finish_and_clear();
    }

    #[test]
    fn test_assemble_report_includes_long_read_metrics() {
        let mut long_read = QcLongRead::default();
        long_read.record_orientation(false, false);
        long_read.record_barcode_extraction(true);
        let report = assemble_report(
            RunReport {
                fastq: FastqReport {
                    fastq: QcFastq::default(),
                    long_read: Some(long_read),
                    middleware: Vec::new(),
                    paired_end: false,
                    post_middleware_records: None,
                },
                alignment: QcAlign::default(),
            },
            None,
        );

        assert_eq!(report["long_read"]["total_reads"], 1);
        assert_eq!(report["long_read"]["barcode_extraction"]["success"], 1);
        assert!(report.get("fastq").is_some());
        assert!(report.get("alignment").is_some());
    }

    #[test]
    fn test_summarize_barcode_diversity() {
        let empty: HashMap<Vec<u8>, usize> = HashMap::new();
        assert_eq!(summarize_barcode_diversity(&empty, 0), (0, 0.0, None));

        let mut collapsed = HashMap::new();
        collapsed.insert(b"ACGTACGT".to_vec(), 99);
        collapsed.insert(b"TTTTTTTT".to_vec(), 1);
        let (n_uniq, top_frac, top_bc) = summarize_barcode_diversity(&collapsed, 100);
        assert_eq!(n_uniq, 2);
        assert_eq!(top_frac, 0.99);
        assert_eq!(top_bc.as_deref(), Some("ACGTACGT"));

        let mut tied = HashMap::new();
        tied.insert(b"GGGG".to_vec(), 5);
        tied.insert(b"AAAA".to_vec(), 5);
        let (n_uniq, top_frac, top_bc) = summarize_barcode_diversity(&tied, 10);
        assert_eq!(n_uniq, 2);
        assert_eq!(top_frac, 0.5);
        assert_eq!(top_bc.as_deref(), Some("AAAA"));
    }
}
