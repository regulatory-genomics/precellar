//! Terminal UCF sinks: aligned records go straight into UCF, with no
//! intermediate fragment TSV or BAM round trip.

use std::cell::RefCell;
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::rc::Rc;

use anyhow::{anyhow, bail, Result};
use noodles_sam as sam;
use precellar::fragment::{IntoFragOpts, IntoFragments};
use precellar::qc::QcFragment;
use precellar::ucf::sc_atac::{sort_snv_rows, strand_flags, Dictionary, ScAtacRow, ScAtacSnvRow};
use precellar::ucf::sc_rna::{
    classify_record, sort_rows as sort_sc_rna_rows, sort_rows_v2 as sort_sc_rna_rows_v2,
    AlignmentPolicy, MissingBarcodePolicy, RnaEvent, ScRnaDisposition, ScRnaRetention, ScRnaRow,
};
use pyo3::prelude::*;
use seqspec::utils::{create_file, Compression};
use ucf_core::BuildInfo;
use ucf_rna::{
    aligned_blocks_from_cigar, pack_rna_coordinate, RnaCigarOpV1, RnaError, ScRnaCellV1,
    ScRnaMetadataV1, ScRnaRowInput, ScRnaV2Cell, ScRnaV2Metadata, ScRnaV2WriteOptions,
    ScRnaV2WriteRequest, ScRnaV2Writer, ScRnaWriteOptions, ScRnaWriteRequest, ScRnaWriter,
    DEFAULT_BLOCK_SIZE_BP, DEFAULT_CELL_TILE_SIZE, UNMAPPED_MATE_LOCUS_ID,
};
use ucf_sc_atac::{
    CellInfoV2, ChromInfoV1, ScAtacError, ScAtacMetadataV2, ScAtacRecordV2, ScAtacWriteOptions,
    ScAtacWriter, DEFAULT_SC_ATAC_SCHEMA_V2,
};

use crate::align::AlignProgressBar;
use crate::sinks::{fragment_file_header, AlignmentContext, AlignmentSink, OutputReport};

type Shared<T> = Rc<RefCell<T>>;

fn shared<T: Default>(value: T) -> Shared<T> {
    Rc::new(RefCell::new(value))
}

fn rna_chromosome_table(header: &sam::Header) -> Result<Vec<ucf_rna::RnaChromosomeV1>> {
    header
        .reference_sequences()
        .iter()
        .enumerate()
        .map(|(index, (name, reference))| {
            Ok(ucf_rna::RnaChromosomeV1 {
                chrom_id: u64::try_from(index)?,
                name: name.to_string(),
                length_bp: reference.length().get() as u64,
            })
        })
        .collect()
}

fn chromosome_table(header: &sam::Header) -> Result<(HashMap<String, u32>, Vec<ChromInfoV1>)> {
    let mut ids = HashMap::new();
    let mut chroms = Vec::new();
    for (index, (name, reference)) in header.reference_sequences().iter().enumerate() {
        let chrom_id = u32::try_from(index)?;
        ids.insert(name.to_string(), chrom_id);
        chroms.push(ChromInfoV1 {
            chrom_id,
            name: name.to_string(),
            length_bp: reference.length().get() as u64,
        });
    }
    if chroms.is_empty() {
        bail!("the alignment header declares no reference sequences");
    }
    Ok((ids, chroms))
}

fn build_info(context: &AlignmentContext) -> BuildInfo {
    BuildInfo {
        created_by: format!("precellar {}", env!("CARGO_PKG_VERSION")),
        created_at_utc: epoch_seconds(),
        source_paths: context.source_paths.clone(),
    }
}

fn epoch_nanos() -> u128 {
    use std::time::{SystemTime, UNIX_EPOCH};
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_nanos())
        .unwrap_or_default()
}

fn epoch_seconds() -> String {
    use std::time::{SystemTime, UNIX_EPOCH};
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_secs().to_string())
        .unwrap_or_default()
}

fn default_snv_path(output: &Path) -> PathBuf {
    PathBuf::from(format!("{}.snv.tsv.zst", output.display()))
}

fn default_rna_evidence_path(output: &Path) -> PathBuf {
    PathBuf::from(format!("{}.evidence.tsv.zst", output.display()))
}

const RNA_EVIDENCE_HEADER: &str =
    "#sc_rna_evidence_v1\trow_index\tread_pos\tref_offset\top\tref_base\tread_base\tbase_qual";

fn write_rna_evidence_line(
    writer: &mut dyn Write,
    row_index: u64,
    event: &RnaEvent,
) -> std::io::Result<()> {
    writeln!(
        writer,
        "{row_index}\t{}\t{}\t{}\t{}\t{}\t{}",
        event.read_pos,
        event.ref_offset,
        event.op as char,
        event.ref_base as char,
        event.read_base as char,
        event.qual,
    )
}

fn record_error(slot: &Shared<Option<anyhow::Error>>, error: impl Into<anyhow::Error>) {
    let mut slot = slot.borrow_mut();
    if slot.is_none() {
        *slot = Some(error.into());
    }
}

fn single_assay_id(assays: &[seqspec::Assay]) -> Result<Option<String>> {
    match assays {
        [assay] => Ok(Some(assay.assay_id.clone())),
        _ => bail!(
            "UCF sinks write one assay per output; found {} assays",
            assays.len()
        ),
    }
}

/// One output in the pair of files published by the scATAC sink.
///
/// The staging file is removed on drop unless it was published. The caller
/// publishes the main UCF and optional sidecar together with rollback for
/// ordinary rename errors.
struct AtomicOutput {
    output: PathBuf,
    staging: PathBuf,
    committed: bool,
}

impl AtomicOutput {
    fn new(output: &Path) -> Result<Self> {
        let parent = output
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let name = output
            .file_name()
            .and_then(|name| name.to_str())
            .unwrap_or("sidecar");
        let staging = parent.join(format!(
            ".{name}.{}-{}.tmp",
            std::process::id(),
            epoch_nanos()
        ));
        Ok(Self {
            output: output.to_path_buf(),
            staging,
            committed: false,
        })
    }

    fn path(&self) -> &Path {
        &self.staging
    }
}

impl Drop for AtomicOutput {
    fn drop(&mut self) {
        if !self.committed {
            let _ = std::fs::remove_file(&self.staging);
        }
    }
}

fn comparable_output_path(path: &Path) -> Result<PathBuf> {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()?.join(path)
    };
    let mut normalized = PathBuf::new();
    for component in absolute.components() {
        match component {
            std::path::Component::CurDir => {}
            std::path::Component::ParentDir => {
                normalized.pop();
            }
            _ => normalized.push(component.as_os_str()),
        }
    }
    if normalized.exists() {
        return Ok(std::fs::canonicalize(normalized)?);
    }
    if let (Some(parent), Some(name)) = (normalized.parent(), normalized.file_name()) {
        if let Ok(parent) = std::fs::canonicalize(parent) {
            return Ok(parent.join(name));
        }
    }
    Ok(normalized)
}

fn validate_output_paths(main: &Path, sidecar: &Path) -> Result<()> {
    if comparable_output_path(main)? == comparable_output_path(sidecar)? {
        bail!("UCF and SNV sidecar outputs must be different paths");
    }
    Ok(())
}

fn write_sidecar_line(writer: &mut dyn Write, line: &str) -> std::io::Result<()> {
    writeln!(writer, "{line}")
}

fn backup_existing_output(output: &Path) -> Result<Option<PathBuf>> {
    let metadata = match std::fs::symlink_metadata(output) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(error.into()),
    };
    if !metadata.file_type().is_file() && !metadata.file_type().is_symlink() {
        bail!("output path is not a regular file: {}", output.display());
    }
    let parent = output
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let name = output
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or("output");
    let backup = parent.join(format!(
        ".{name}.backup-{}-{}",
        std::process::id(),
        epoch_nanos()
    ));
    std::fs::rename(output, &backup)
        .map_err(|error| anyhow!("cannot stage existing {}: {error}", output.display()))?;
    Ok(Some(backup))
}

fn restore_output(output: &Path, backup: Option<PathBuf>, published: bool) -> Result<()> {
    if published && output.exists() {
        std::fs::remove_file(output)
            .map_err(|error| anyhow!("cannot remove published {}: {error}", output.display()))?;
    }
    if let Some(backup) = backup {
        std::fs::rename(&backup, output)
            .map_err(|error| anyhow!("cannot restore previous {}: {error}", output.display()))?;
    }
    Ok(())
}

fn publish_output_pair(
    main: &mut AtomicOutput,
    mut sidecar: Option<&mut AtomicOutput>,
) -> Result<()> {
    if let Some(sidecar) = sidecar.as_deref() {
        validate_output_paths(&main.output, &sidecar.output)?;
    }

    let mut main_backup = None;
    let mut sidecar_backup = None;
    let mut main_published = false;
    let mut sidecar_published = false;
    let result = (|| {
        main_backup = backup_existing_output(&main.output)?;
        if let Some(sidecar) = sidecar.as_deref_mut() {
            sidecar_backup = backup_existing_output(&sidecar.output)?;
            std::fs::rename(&sidecar.staging, &sidecar.output)
                .map_err(|error| anyhow!("cannot publish {}: {error}", sidecar.output.display()))?;
            sidecar.committed = true;
            sidecar_published = true;
        }
        std::fs::rename(&main.staging, &main.output)
            .map_err(|error| anyhow!("cannot publish {}: {error}", main.output.display()))?;
        main.committed = true;
        main_published = true;
        Ok(())
    })();

    if let Err(error) = result {
        let rollback = restore_output(&main.output, main_backup, main_published).and_then(|_| {
            match sidecar.as_deref() {
                Some(sidecar) => restore_output(&sidecar.output, sidecar_backup, sidecar_published),
                None => Ok(()),
            }
        });
        return match rollback {
            Ok(()) => Err(error),
            Err(rollback_error) => Err(anyhow!("{error}; rollback failed: {rollback_error}")),
        };
    }

    if let Some(backup) = main_backup {
        let _ = std::fs::remove_file(backup);
    }
    if let Some(backup) = sidecar_backup {
        let _ = std::fs::remove_file(backup);
    }
    Ok(())
}

fn parse_alignment_policy(value: &str) -> Result<AlignmentPolicy> {
    match value {
        "primary" => Ok(AlignmentPolicy::Primary),
        "all" => Ok(AlignmentPolicy::All),
        _ => bail!("alignments must be 'primary' or 'all'"),
    }
}

fn parse_missing_barcode_policy(value: &str) -> Result<MissingBarcodePolicy> {
    match value {
        "drop" => Ok(MissingBarcodePolicy::Drop),
        "error" => Ok(MissingBarcodePolicy::Error),
        _ => bail!("on_missing_barcode must be 'drop' or 'error'"),
    }
}

fn parse_rna_storage(value: &str) -> Result<RnaStorage> {
    match value {
        "v1" => Ok(RnaStorage::V1),
        "v2" => Ok(RnaStorage::V2),
        _ => bail!("storage must be 'v1' or 'v2'"),
    }
}

fn add_retention(
    metrics: &mut serde_json::Map<String, serde_json::Value>,
    retention: &ScRnaRetention,
) {
    metrics.insert("records_stored".to_owned(), retention.stored.into());
    metrics.insert("records_unmapped".to_owned(), retention.unmapped.into());
    metrics.insert("records_secondary".to_owned(), retention.secondary.into());
    metrics.insert(
        "records_supplementary".to_owned(),
        retention.supplementary.into(),
    );
    metrics.insert(
        "records_missing_barcode".to_owned(),
        retention.missing_barcode.into(),
    );
    metrics.insert(
        "records_missing_reference".to_owned(),
        retention.missing_reference.into(),
    );
    metrics.insert(
        "records_empty_cigar".to_owned(),
        retention.empty_cigar.into(),
    );
}

#[pyclass(module = "precellar.sinks", name = "ScAtacUcfSink")]
pub(crate) struct ScAtacUcfSink {
    output: PathBuf,
    shift_left: i64,
    shift_right: i64,
    compute_snv: bool,
    snv_output: Option<PathBuf>,
    block_size: u32,
    chunk_rows: usize,
    sort_chunk_size: usize,
    zstd_level: i32,
}

#[pymethods]
impl ScAtacUcfSink {
    /// Write deduplicated fragments directly as an scATAC UCF v2 file.
    ///
    /// Parameters
    /// ----------
    /// output : pathlib.Path | str
    ///     Destination UCF path. The file appears only after a successful write.
    /// shift_left : int, keyword-only, default=4
    ///     Shift applied to the left end of paired-end fragments.
    /// shift_right : int, keyword-only, default=-5
    ///     Shift applied to the right end of paired-end fragments.
    /// compute_snv : bool, keyword-only, default=False
    ///     Also write the fragment SNV sidecar.
    /// snv_output : pathlib.Path | str, optional
    ///     Sidecar path. Defaults to `<output>.snv.tsv.zst`.
    /// block_size : int, keyword-only, default=65536
    ///     Genomic block size stored in UCF chunk summaries.
    /// compute_snv : bool, keyword-only, default=False
    ///     Also write per-row mismatch/indel evidence (`sc_rna_evidence_v1`).
    /// snv_output : pathlib.Path | str, optional
    ///     Evidence path. Defaults to `<output>.evidence.tsv.zst`.
    /// min_base_qual : int, keyword-only, default=0
    ///     Drop substitutions/insertions whose read base quality is below this.
    /// chunk_rows : int, keyword-only, default=65536
    ///     Target rows per independently decodable UCF chunk.
    /// sort_chunk_size : int, keyword-only, default=1000000
    ///     Records buffered in memory before an external-sort run is spilled.
    /// zstd_level : int, keyword-only, default=2
    ///     UCF payload compression level.
    ///
    /// Notes
    /// -----
    /// One assay per output. The assay id is used as the UCF sample id and the
    /// cell dictionary contains observed barcodes only. The SNV sidecar is a
    /// separate file so existing scATAC UCF readers keep working unchanged.
    #[new]
    #[pyo3(signature = (
        output, *, shift_left=4, shift_right=-5, compute_snv=false,
        snv_output=None, block_size=65536, chunk_rows=65536,
        sort_chunk_size=1_000_000, zstd_level=2
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        output: PathBuf,
        shift_left: i64,
        shift_right: i64,
        compute_snv: bool,
        snv_output: Option<PathBuf>,
        block_size: u32,
        chunk_rows: usize,
        sort_chunk_size: usize,
        zstd_level: i32,
    ) -> Result<Self> {
        if block_size == 0 {
            bail!("block_size must be greater than zero");
        }
        if chunk_rows == 0 {
            bail!("chunk_rows must be greater than zero");
        }
        if sort_chunk_size == 0 {
            bail!("sort_chunk_size must be greater than zero");
        }
        if !(1..=22).contains(&zstd_level) {
            bail!("zstd_level must be in 1..=22");
        }
        if snv_output.is_some() && !compute_snv {
            bail!("snv_output requires compute_snv=True");
        }
        if compute_snv {
            let sidecar = snv_output
                .clone()
                .unwrap_or_else(|| default_snv_path(&output));
            validate_output_paths(&output, &sidecar)?;
        }
        Ok(Self {
            output,
            shift_left,
            shift_right,
            compute_snv,
            snv_output,
            block_size,
            chunk_rows,
            sort_chunk_size,
            zstd_level,
        })
    }
}

impl AlignmentSink for ScAtacUcfSink {
    fn sample_id(&self, assays: &[seqspec::Assay]) -> Result<Option<String>> {
        single_assay_id(assays)
    }

    fn consume<'py, 'stream>(
        &self,
        py: Python<'py>,
        header: &sam::Header,
        alignments: &mut AlignProgressBar<'_>,
        context: &mut AlignmentContext,
    ) -> Result<Option<OutputReport>> {
        let (chrom_ids, chromosomes) = chromosome_table(header)?;
        let cells: Shared<Dictionary> = shared(Dictionary::default());
        let qc: Shared<QcFragment> = shared(QcFragment::default());
        let error: Shared<Option<anyhow::Error>> = shared(None);
        {
            let mut qc = qc.borrow_mut();
            for mito in &context.mito_dna {
                qc.add_mito_dna(mito);
            }
        }
        let opts = IntoFragOpts {
            shift_left: self.shift_left,
            shift_right: self.shift_right,
            temp_dir: context.temp_dir.clone(),
            compute_snv: self.compute_snv,
            chunk_size: self.sort_chunk_size,
            ..Default::default()
        };

        let unique = (&mut *alignments).into_fragments(header, opts);
        let records = {
            let cells = Rc::clone(&cells);
            let qc = Rc::clone(&qc);
            let error_slot = Rc::clone(&error);
            let mut groups = (&unique).into_iter();
            let mut buffer: std::vec::IntoIter<ScAtacSnvRow> = Vec::new().into_iter();
            let rows = std::iter::from_fn(move || loop {
                if let Some(row) = buffer.next() {
                    return Some(row);
                }
                let Some(group) = groups.next() else {
                    return None;
                };
                let mut out = Vec::with_capacity(group.len());
                for fragment in &group {
                    if let Err(error) = py.check_signals() {
                        record_error(&error_slot, error);
                        return None;
                    }
                    let Some(&chrom_id) = chrom_ids.get(&fragment.chrom) else {
                        record_error(
                            &error_slot,
                            anyhow!("fragment references unknown chromosome {}", fragment.chrom),
                        );
                        return None;
                    };
                    let (Ok(start), Ok(end)) =
                        (u32::try_from(fragment.start), u32::try_from(fragment.end))
                    else {
                        record_error(
                            &error_slot,
                            anyhow!("fragment coordinate exceeds u32: {fragment}"),
                        );
                        return None;
                    };
                    qc.borrow_mut().update(fragment);
                    let cell_id = cells
                        .borrow_mut()
                        .id(fragment.barcode.as_deref().unwrap_or("."));
                    out.push(ScAtacSnvRow {
                        row: ScAtacRow {
                            chrom_id,
                            start,
                            end,
                            cell_id,
                            multiplicity: fragment.count,
                            flags: strand_flags(fragment.strand),
                        },
                        line: if self.compute_snv {
                            fragment.to_string()
                        } else {
                            String::new()
                        },
                    });
                }
                buffer = out.into_iter();
            });
            sort_snv_rows(rows, context.temp_dir.clone(), self.sort_chunk_size)?
        };
        if let Some(error) = error.borrow_mut().take() {
            return Err(error);
        }

        let cell_entries = cells
            .borrow()
            .entries()
            .iter()
            .enumerate()
            .map(|(index, barcode)| {
                Ok(CellInfoV2 {
                    cell_id: u32::try_from(index)?,
                    sample_id: context.sample_id.clone(),
                    barcode: barcode.clone(),
                    cell_key: format!("{}:{barcode}", context.sample_id),
                    order_rank: None,
                    tile_id: None,
                })
            })
            .collect::<Result<Vec<_>>>()?;

        let sidecar_path = if self.compute_snv {
            Some(
                self.snv_output
                    .clone()
                    .unwrap_or_else(|| default_snv_path(&self.output)),
            )
        } else {
            None
        };
        let mut main_output = AtomicOutput::new(&self.output)?;
        let mut sidecar = match &sidecar_path {
            Some(path) => Some(AtomicOutput::new(path)?),
            None => None,
        };
        let mut snv_writer = match &sidecar {
            Some(sidecar) => Some(create_file(
                sidecar.path().to_path_buf(),
                Some(Compression::Zstd),
                None,
                context.num_threads as u32,
            )?),
            None => None,
        };
        if let Some(writer) = snv_writer.as_mut() {
            writeln!(
                writer,
                "{}",
                fragment_file_header(self.compute_snv, self.shift_left, self.shift_right)
            )?;
        }

        let metadata = ScAtacMetadataV2::new(
            DEFAULT_SC_ATAC_SCHEMA_V2,
            2,
            self.block_size,
            0,
            0,
            chromosomes,
        );
        let mut records = records;
        let stream = std::iter::from_fn(|| {
            let next = match records.next()? {
                Ok(next) => next,
                Err(error) => return Some(Err(ScAtacError::Invalid(error.to_string()))),
            };
            if let Some(sidecar) = snv_writer.as_mut() {
                if let Err(error) = write_sidecar_line(sidecar.as_mut(), &next.line) {
                    return Some(Err(ScAtacError::Invalid(format!(
                        "write SNV sidecar: {error}"
                    ))));
                }
            }
            Some(Ok(ScAtacRecordV2::new(
                next.row.chrom_id,
                next.row.start,
                next.row.end,
                next.row.cell_id,
                next.row.multiplicity,
                next.row.flags,
            )))
        });
        ScAtacWriter::write_file_v2_iter_fallible_with_options_auto_counts_zstd(
            main_output.path(),
            &metadata,
            &cell_entries,
            stream,
            build_info(context),
            ScAtacWriteOptions {
                chunk_target_rows: self.chunk_rows,
                span_blocks: false,
            },
            self.zstd_level,
        )?;
        if let Some(error) = error.borrow_mut().take() {
            return Err(error);
        }
        if let Some(mut writer) = snv_writer.take() {
            writer.flush()?;
            drop(writer);
            if let Some(sidecar) = sidecar.as_ref() {
                std::fs::File::open(sidecar.path())?.sync_all()?;
            }
        }
        std::fs::File::open(main_output.path())?.sync_all()?;
        publish_output_pair(&mut main_output, sidecar.as_mut())?;

        let serde_json::Value::Object(mut metrics) = std::mem::take(&mut *qc.borrow_mut()).into()
        else {
            bail!("fragment QC metrics are not a JSON object");
        };
        metrics.insert(
            "cells".to_owned(),
            serde_json::Value::from(cell_entries.len()),
        );
        metrics.insert(
            "sort_chunk_size".to_owned(),
            serde_json::Value::from(self.sort_chunk_size),
        );
        if let Some(path) = &sidecar_path {
            metrics.insert(
                "snv_sidecar".to_owned(),
                serde_json::Value::String(path.display().to_string()),
            );
        }
        Ok(Some(OutputReport {
            name: "sc_atac_ucf".to_owned(),
            metrics: serde_json::Value::Object(metrics),
        }))
    }
}

/// On-disk scRNA alignment storage version.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RnaStorage {
    V1,
    V2,
}

#[pyclass(module = "precellar.sinks", name = "ScRnaUcfSink")]
pub(crate) struct ScRnaUcfSink {
    end_memory: bool,
    end_memory_mb: usize,
    end_v3: bool,
    end_evidence: bool,
    end_window: usize,
    end_block_rows: usize,
    end_tail_anchor: bool,
    output: PathBuf,
    alignments: AlignmentPolicy,
    on_missing_barcode: MissingBarcodePolicy,
    compute_snv: bool,
    snv_output: Option<PathBuf>,
    min_base_qual: u8,
    chunk_rows: usize,
    sort_chunk_size: usize,
    zstd_level: i32,
    storage: RnaStorage,
    block_size_bp: u32,
    cell_tile_size: u32,
    has_mate_columns: Option<bool>,
    has_template_length_column: Option<bool>,
}

#[pymethods]
impl ScRnaUcfSink {
    /// Write mapped alignments directly as a cell-aware scRNA UCF.
    ///
    /// Parameters
    /// ----------
    /// output : pathlib.Path | str
    ///     Destination UCF path. The file appears only after a successful write.
    /// alignments : {"primary", "all"}, keyword-only, default="primary"
    ///     Store primary alignments only, or every mapped alignment. Excluded
    ///     secondary/supplementary alignments are counted in the report.
    /// on_missing_barcode : {"drop", "error"}, keyword-only, default="drop"
    ///     Skip mapped records without a CB tag and count them, or fail.
    /// end_evidence : bool, keyword-only, default=False
    ///     Capture physical end observations separately for primary v2 data.
    /// end_staging : {"disk", "memory"}, default="disk"
    ///     Stream sorted frames under temp_dir, or explicitly hold a bounded batch in RAM.
    /// end_memory_mb : int, default=512
    ///     MiB budget for end sorting; at least 64. Excludes aligner and UCF writers.
    /// end_format : {"v2", "v3"}, default="v2"
    ///     Sidecar version, independent of the main storage layout.
    /// end_window : int, keyword-only, default=16
    ///     Raw bases on each side of the target boundary, in addition to clips.
    /// end_tail_anchor : bool, keyword-only, default=False
    ///     Preserve up to the full target when needed to anchor a terminal poly(A) or leading poly(T) run.
    /// end_block_rows : int, keyword-only, default=256
    ///     Evidence records per independently compressed frame (1..8192).
    /// chunk_rows : int, keyword-only, default=65536
    ///     Target rows per independently decodable UCF chunk.
    /// sort_chunk_size : int, keyword-only, default=1000000
    ///     Records buffered in memory before an external-sort run is spilled.
    /// zstd_level : int, keyword-only, default=19
    ///     UCF payload compression level.
    ///
    /// Notes
    /// -----
    /// One assay per output. Stores coordinates, CIGAR, aligned blocks, flags,
    /// NH, MAPQ, cell barcode, and exact UMI. Read sequence, quality, QNAME, and
    /// arbitrary SAM tags stay in the source BAM. The family is
    /// `sc_rna_alignment`, which is distinct from bulk `rna_alignment`.
    #[new]
    #[pyo3(signature = (
        output, *, alignments="primary", on_missing_barcode="drop",
        compute_snv=false, snv_output=None, min_base_qual=0,
        chunk_rows=65536, sort_chunk_size=1_000_000, zstd_level=19,
        storage="v1", block_size_bp=DEFAULT_BLOCK_SIZE_BP,
        cell_tile_size=DEFAULT_CELL_TILE_SIZE,
        has_mate_columns=None, has_template_length_column=None,end_evidence=false,end_window=16,end_block_rows=256,end_tail_anchor=false, end_staging="disk",end_memory_mb=512,end_format="v2"
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        output: PathBuf,
        alignments: &str,
        on_missing_barcode: &str,
        compute_snv: bool,
        snv_output: Option<PathBuf>,
        min_base_qual: u8,
        chunk_rows: usize,
        sort_chunk_size: usize,
        zstd_level: i32,
        storage: &str,
        block_size_bp: u32,
        cell_tile_size: u32,
        has_mate_columns: Option<bool>,
        has_template_length_column: Option<bool>,
        end_evidence: bool,
        end_window: usize,
        end_block_rows: usize,
        end_tail_anchor: bool,
        end_staging: &str,
        end_memory_mb: usize,
        end_format: &str,
    ) -> Result<Self> {
        if !matches!(end_staging, "disk" | "memory")
            || end_memory_mb < 64
            || end_memory_mb.checked_mul(1 << 20).is_none()
        {
            bail!("expected end_staging=disk|memory and end_memory_mb>=64");
        }
        if !matches!(end_format, "v2" | "v3") {
            bail!("expected end_format=v2|v3");
        }
        if !(1..=8192).contains(&end_block_rows) {
            bail!("end_block_rows must be 1..8192")
        }
        if end_evidence {
            if storage != "v2" || alignments != "primary" || !(1..=4096).contains(&end_window) {
                bail!("end_evidence requires v2, primary, end_window=1..4096")
            }
            let path = output.with_extension("ends");
            validate_output_paths(&output, &path)?;
            if let Some(snv) = &snv_output {
                validate_output_paths(snv, &path)?;
            }
        }
        if chunk_rows == 0 {
            bail!("chunk_rows must be greater than zero");
        }
        if sort_chunk_size == 0 {
            bail!("sort_chunk_size must be greater than zero");
        }
        if !(1..=22).contains(&zstd_level) {
            bail!("zstd_level must be in 1..=22");
        }
        if snv_output.is_some() && !compute_snv {
            bail!("snv_output requires compute_snv=True");
        }
        if compute_snv {
            let sidecar = snv_output
                .clone()
                .unwrap_or_else(|| default_rna_evidence_path(&output));
            validate_output_paths(&output, &sidecar)?;
        }
        if block_size_bp == 0 {
            bail!("block_size_bp must be greater than zero");
        }
        if cell_tile_size == 0 {
            bail!("cell_tile_size must be greater than zero");
        }
        if cell_tile_size > u32::from(u16::MAX) + 1 {
            bail!("cell_tile_size must not exceed 65536");
        }
        Ok(Self {
            output,
            end_evidence,
            end_memory: end_staging == "memory",
            end_memory_mb,
            end_v3: end_format == "v3",
            end_window,
            end_block_rows,
            end_tail_anchor,
            alignments: parse_alignment_policy(alignments)?,
            on_missing_barcode: parse_missing_barcode_policy(on_missing_barcode)?,
            compute_snv,
            snv_output,
            min_base_qual,
            chunk_rows,
            sort_chunk_size,
            zstd_level,
            storage: parse_rna_storage(storage)?,
            block_size_bp,
            cell_tile_size,
            has_mate_columns,
            has_template_length_column,
        })
    }
}

#[derive(Default)]
struct ScRnaTotals {
    blocks: u64,
    cigars: u64,
    max_span: u32,
    evidence_events: u64,
    rows_with_evidence: u64,
    rows_missing_md: u64,
}

pub(crate) fn register_ucf_sinks(sinks: &Bound<'_, PyModule>) -> PyResult<()> {
    sinks.add_class::<ScAtacUcfSink>()?;
    sinks.add_class::<ScRnaUcfSink>()?;
    Ok(())
}

impl AlignmentSink for ScRnaUcfSink {
    fn capture_ends(&self) -> bool {
        self.end_evidence
    }
    fn sample_id(&self, assays: &[seqspec::Assay]) -> Result<Option<String>> {
        single_assay_id(assays)
    }

    fn consume<'py, 'stream>(
        &self,
        py: Python<'py>,
        header: &sam::Header,
        alignments: &mut AlignProgressBar<'_>,
        context: &mut AlignmentContext,
    ) -> Result<Option<OutputReport>> {
        let chromosomes = rna_chromosome_table(header)?;
        let mut end_out = self
            .end_evidence
            .then(|| AtomicOutput::new(&self.output.with_extension("ends")))
            .transpose()?;
        let started = std::time::Instant::now();
        let workers = (context.num_threads as usize / 6)
            .clamp(1, 4)
            .min((self.end_memory_mb / 64).max(1));
        let ends = RefCell::new(
            end_out
                .as_ref()
                .map(|a| -> Result<_> {
                    if !self.end_v3 {
                        return Ok(ucf_rna::ends::Writer::new(a.path(), self.end_block_rows)?);
                    }
                    let mut writer = ucf_rna::ends::Writer::new_v3(a.path(), self.end_block_rows)?;
                    writer.set_capture(serde_json::json!({
                        "window": self.end_window, "tail_anchor": self.end_tail_anchor,
                        "profile": "full", "quality": "phred", "exclusion_stream": true
                    }))?;
                    writer.set_workers(workers)?;
                    Ok(writer)
                })
                .transpose()?,
        );
        let wait = std::cell::Cell::new(std::time::Duration::ZERO);
        let stage = RefCell::new(
            self.end_evidence
                .then(|| {
                    precellar::ucf::end_sort::EndSort::new(
                        context.temp_dir.as_deref(),
                        self.end_memory,
                        self.end_memory_mb,
                        self.sort_chunk_size,
                        self.block_size_bp,
                        self.cell_tile_size,
                    )
                })
                .transpose()?,
        );
        let mut stage_stats = None;
        let cells: Shared<Dictionary> = shared(Dictionary::default());
        let umis: Shared<Dictionary> = shared(Dictionary::default());
        let totals: Shared<ScRnaTotals> = shared(ScRnaTotals::default());
        let retention: Shared<ScRnaRetention> = shared(ScRnaRetention::default());
        let error: Shared<Option<anyhow::Error>> = shared(None);

        let rows = {
            let cells = Rc::clone(&cells);
            let umis = Rc::clone(&umis);
            let totals = Rc::clone(&totals);
            let retention = Rc::clone(&retention);
            let error_slot = Rc::clone(&error);
            let ends = &ends;
            let stage = &stage;
            let wait = &wait;
            let mut records: std::vec::IntoIter<ScRnaRow> = Vec::new().into_iter();
            let rows = std::iter::from_fn(move || loop {
                if let Some(row) = records.next() {
                    return Some(row);
                }
                let mark = std::time::Instant::now();
                let chunk = alignments.next();
                wait.set(wait.get() + mark.elapsed());
                let chunk = chunk?;
                if let Err(err) = py.check_signals() {
                    record_error(&error_slot, err);
                    return None;
                }
                const EVIDENCE_BATCH: usize = 8192;
                let mut pending =
                    Vec::with_capacity(if self.end_evidence { EVIDENCE_BATCH } else { 0 });
                let process = |pending: &mut Vec<crate::rna_ends::Pending>| -> Result<()> {
                    if pending.is_empty() {
                        return Ok(());
                    }
                    let mut ends = ends.borrow_mut();
                    let mut sorter = stage.borrow_mut();
                    crate::rna_ends::consume(
                        pending,
                        self.end_window,
                        self.end_tail_anchor,
                        sorter
                            .as_mut()
                            .ok_or_else(|| anyhow!("missing end sorter"))?,
                        ends.as_mut().ok_or_else(|| anyhow!("missing end writer"))?,
                    )
                };
                let mut out = Vec::new();
                for (read1, read2) in chunk {
                    for (slot, record) in [(false, read1), (true, read2)] {
                        let Some(record) = record else { continue };
                        for alignment in record.iter() {
                            match classify_record(
                                alignment,
                                |barcode| cells.borrow_mut().id(barcode),
                                |umi| umis.borrow_mut().id(umi),
                                self.alignments,
                                self.on_missing_barcode,
                                self.compute_snv,
                            ) {
                                Ok(disposition) => {
                                    retention.borrow_mut().record(&disposition);
                                    if let ScRnaDisposition::Stored(row) = &disposition {
                                        let mut totals = totals.borrow_mut();
                                        totals.blocks = totals
                                            .blocks
                                            .saturating_add(u64::from(row.block_count));
                                        totals.cigars =
                                            totals.cigars.saturating_add(row.cigar.len() as u64);
                                        totals.max_span = totals.max_span.max(row.reference_span);
                                        if !row.events.is_empty() {
                                            totals.rows_with_evidence =
                                                totals.rows_with_evidence.saturating_add(1);
                                            totals.evidence_events = totals
                                                .evidence_events
                                                .saturating_add(row.events.len() as u64);
                                        }
                                        if row.missing_md {
                                            totals.rows_missing_md =
                                                totals.rows_missing_md.saturating_add(1);
                                        }
                                    }
                                    if self.end_evidence {
                                        let Some(capture) = record.capture.clone() else {
                                            record_error(
                                                &error_slot,
                                                anyhow!("missing raw read association"),
                                            );
                                            return None;
                                        };
                                        let md = alignment.data()
                                            .get(&sam::alignment::record::data::field::Tag::MISMATCHED_POSITIONS)
                                            .is_some();
                                        pending.push((disposition, capture, slot, md));
                                        if pending.len() == EVIDENCE_BATCH {
                                            if let Err(e) = process(&mut pending) {
                                                record_error(&error_slot, e);
                                                return None;
                                            }
                                        }
                                    } else if let ScRnaDisposition::Stored(row) = disposition {
                                        out.push(row);
                                    }
                                }
                                Err(err) => {
                                    record_error(&error_slot, err);
                                    return None;
                                }
                            }
                        }
                    }
                }
                if let Err(e) = process(&mut pending) {
                    record_error(&error_slot, e);
                    return None;
                }
                records = out.into_iter();
            });
            if self.end_evidence {
                // Classification drains straight into the sorter, without retaining a whole alignment chunk of evidence.
                for _ in rows {
                    bail!("evidence bypassed sorter");
                }
                if let Some(e) = error.borrow_mut().take() {
                    return Err(e);
                }
                let (sorted, stats) = stage
                    .borrow_mut()
                    .take()
                    .ok_or_else(|| anyhow!("missing end sort"))?
                    .finish()?;
                stage_stats = Some(stats);
                Box::new(sorted.map(|x| x.map(|(row, e)| (row, Some(e)))))
                    as Box<
                        dyn Iterator<Item = Result<(ScRnaRow, Option<ucf_rna::ends::EndEvidence>)>>,
                    >
            } else {
                let plain = match self.storage {
                    RnaStorage::V1 => Box::new(sort_sc_rna_rows(
                        rows,
                        context.temp_dir.clone(),
                        self.sort_chunk_size,
                    )?)
                        as Box<dyn ExactSizeIterator<Item = anyhow::Result<ScRnaRow>>>,
                    RnaStorage::V2 => Box::new(sort_sc_rna_rows_v2(
                        rows,
                        context.temp_dir.clone(),
                        self.sort_chunk_size,
                        self.block_size_bp,
                        self.cell_tile_size,
                    )?),
                };
                Box::new(plain.map(|x| x.map(|row| (row, None))))
            }
        };
        if let Some(error) = error.borrow_mut().take() {
            return Err(error);
        }

        let prepared = started.elapsed();
        let mut progress = std::time::Instant::now();
        let cell_entries = cells
            .borrow()
            .entries()
            .iter()
            .enumerate()
            .map(|(index, barcode)| {
                Ok(ScRnaCellV1::new(
                    u32::try_from(index)?,
                    context.sample_id.clone(),
                    barcode.clone(),
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        let umi_entries: Vec<String> = umis.borrow().entries().to_vec();
        let totals = totals.borrow();
        let retention = retention.borrow();
        let metadata = ScRnaMetadataV1 {
            schema: "sc_rna_alignment_v1".to_owned(),
            schema_version: 1,
            source_format: "precellar".to_owned(),
            total_record_count: retention.stored + retention.excluded(),
            stored_alignment_count: retention.stored,
            unmapped_record_count: retention.unmapped,
            total_block_count: totals.blocks,
            total_cigar_op_count: totals.cigars,
            max_alignment_span_bp: totals.max_span,
            cell_count: cell_entries.len() as u64,
            umi_count: umi_entries.len() as u64,
            chromosomes: chromosomes.clone(),
        };

        let sidecar_path = if self.compute_snv {
            Some(
                self.snv_output
                    .clone()
                    .unwrap_or_else(|| default_rna_evidence_path(&self.output)),
            )
        } else {
            None
        };
        let mut main_output = match &sidecar_path {
            None if self.end_evidence => Some(AtomicOutput::new(&self.output)?),
            Some(_) => Some(AtomicOutput::new(&self.output)?),
            None => None,
        };
        let mut sidecar = match &sidecar_path {
            Some(path) => Some(AtomicOutput::new(path)?),
            None => None,
        };
        let mut evidence_writer = match &sidecar {
            Some(sidecar) => {
                let mut writer = create_file(
                    sidecar.path().to_path_buf(),
                    Some(Compression::Zstd),
                    None,
                    context.num_threads as u32,
                )?;
                writeln!(writer, "{RNA_EVIDENCE_HEADER}")?;
                Some(writer)
            }
            None => None,
        };
        let write_error: Shared<Option<anyhow::Error>> = shared(None);
        let mut row_index: u64 = 0;

        let mut records = rows;
        let stream = std::iter::from_fn(|| {
            let (row, end_ev) = match records.next()? {
                Ok(row) => row,
                Err(err) => return Some(Err(RnaError::Invalid(err.to_string()))),
            };
            let mut cigar_ops = Vec::with_capacity(row.cigar.len());
            for &(len, code) in &row.cigar {
                match RnaCigarOpV1::new(len, code) {
                    Ok(op) => cigar_ops.push(op),
                    Err(err) => return Some(Err(err)),
                }
            }
            if let Err(err) = aligned_blocks_from_cigar(&cigar_ops) {
                return Some(Err(err));
            }
            if let Some(writer) = evidence_writer.as_mut() {
                for event in &row.events {
                    if self.min_base_qual > 0 && event.op != b'D' && event.qual < self.min_base_qual
                    {
                        continue;
                    }
                    if let Err(err) = write_rna_evidence_line(writer, row_index, event) {
                        record_error(&write_error, err);
                        return Some(Err(RnaError::Invalid(
                            "cannot write scRNA evidence sidecar".to_owned(),
                        )));
                    }
                }
            }
            if let Some(ev) = end_ev {
                if let Err(e) = ends
                    .borrow_mut()
                    .as_mut()
                    .ok_or_else(|| RnaError::Invalid("missing ends writer".into()))
                    .and_then(|w| w.push(ev))
                {
                    return Some(Err(e));
                }
            }
            if self.end_evidence && row_index % 65536 == 0 && progress.elapsed().as_secs() >= 30 {
                log::info!(
                    "RNA final merge rows={}/{} elapsed_s={:.1}",
                    row_index,
                    retention.stored,
                    (started.elapsed() - prepared).as_secs_f64()
                );
                progress = std::time::Instant::now();
            }
            if row_index % 65536 == 0 {
                if let Err(e) = py.check_signals() {
                    return Some(Err(RnaError::Invalid(e.to_string())));
                }
            }
            row_index = row_index.saturating_add(1);
            Some(Ok(ScRnaRowInput {
                locus_id: pack_rna_coordinate(u64::from(row.chrom_id), u64::from(row.start)),
                mate_locus_id: match (row.mate_chrom_id, row.mate_start) {
                    (Some(chrom), Some(start)) => {
                        pack_rna_coordinate(u64::from(chrom), u64::from(start))
                    }
                    _ => UNMAPPED_MATE_LOCUS_ID,
                },
                template_length: row.template_length,
                sam_flags: row.flags,
                nh: row.nh,
                mapq: row.mapq,
                cell_id: row.cell_id,
                umi_id: row.umi_id,
                cigar: row.cigar,
            }))
        });
        let main_path = main_output
            .as_ref()
            .map(|output| output.path())
            .unwrap_or(self.output.as_path())
            .to_path_buf();
        let build = build_info(context);
        match self.storage {
            RnaStorage::V1 => ScRnaWriter::write_file(
                &main_path,
                ScRnaWriteRequest {
                    metadata: &metadata,
                    cells: &cell_entries,
                    umis: &umi_entries,
                    build,
                    options: ScRnaWriteOptions {
                        chunk_rows: self.chunk_rows,
                        zstd_level: self.zstd_level,
                    },
                },
                stream,
            )?,
            RnaStorage::V2 => {
                let cells_v2 = cell_entries
                    .iter()
                    .map(|cell| {
                        ScRnaV2Cell::new(cell.cell_id, cell.sample_id.clone(), cell.barcode.clone())
                            .with_tile(
                                cell.cell_id / self.cell_tile_size,
                                cell.cell_id % self.cell_tile_size,
                            )
                    })
                    .collect::<Vec<_>>();
                let mut metadata_v2 = ScRnaV2Metadata::new("precellar", chromosomes);
                metadata_v2.block_size_bp = self.block_size_bp;
                metadata_v2.cell_tile_size = self.cell_tile_size;
                metadata_v2.total_record_count = metadata.total_record_count;
                metadata_v2.stored_alignment_count = metadata.stored_alignment_count;
                metadata_v2.unmapped_record_count = metadata.unmapped_record_count;
                metadata_v2.total_block_count = metadata.total_block_count;
                metadata_v2.total_cigar_op_count = metadata.total_cigar_op_count;
                metadata_v2.max_alignment_span_bp = metadata.max_alignment_span_bp;
                metadata_v2.cell_count = metadata.cell_count;
                metadata_v2.umi_count = metadata.umi_count;
                // Default to the lossless profile: all-zero mate/template
                // columns cost almost nothing after compression.
                metadata_v2.has_mate_columns = self.has_mate_columns.unwrap_or(true);
                metadata_v2.has_template_length_column =
                    self.has_template_length_column.unwrap_or(true);
                ScRnaV2Writer::write_file(
                    &main_path,
                    ScRnaV2WriteRequest {
                        metadata: &metadata_v2,
                        cells: &cells_v2,
                        umis: &umi_entries,
                        build,
                        options: ScRnaV2WriteOptions {
                            chunk_rows: self.chunk_rows,
                            zstd_level: self.zstd_level,
                            has_mate_columns: metadata_v2.has_mate_columns,
                            has_template_length_column: metadata_v2.has_template_length_column,
                        },
                    },
                    stream,
                )?
            }
        }
        if let Some(err) = write_error.borrow_mut().take() {
            return Err(err);
        }
        if let Some(mut writer) = evidence_writer.take() {
            writer.flush()?;
            drop(writer);
            if let Some(sidecar) = sidecar.as_ref() {
                std::fs::File::open(sidecar.path())?.sync_all()?;
            }
        }
        if let Some(main) = main_output.as_mut() {
            std::fs::File::open(main.path())?.sync_all()?;
            if let (Some(w), Some(out)) = (ends.borrow_mut().take(), end_out.as_mut()) {
                w.finish(&ucf_rna::ends::digest(&main_path)?, retention.stored)?;
                let backup = backup_existing_output(&out.output)?;
                let published = std::fs::rename(&out.staging, &out.output);
                if let Err(err) = published {
                    restore_output(&out.output, backup, false)?;
                    return Err(err.into());
                }
                out.committed = true;
                if let Err(e) = publish_output_pair(main, sidecar.as_mut()) {
                    restore_output(&out.output, backup, true)?;
                    return Err(e);
                }
                if let Some(p) = backup {
                    let _ = std::fs::remove_file(p);
                }
            } else {
                publish_output_pair(main, sidecar.as_mut())?;
            }
        }

        let mut metrics = serde_json::Map::new();
        metrics.insert("cells".to_owned(), cell_entries.len().into());
        metrics.insert("umis".to_owned(), umi_entries.len().into());
        if let Some(m) = stage_stats {
            metrics.insert("end_sort".into(), serde_json::json!({
                "mode": if self.end_memory {"memory"} else {"disk"},
                "format": if self.end_v3 {"v3"} else {"v2"},
                "budget_mib": self.end_memory_mb, "batch_peak_bytes": m.batch_peak_bytes,
                "scratch_peak_bytes": m.scratch_peak_bytes, "written_bytes": m.written_bytes,
                "runs": m.runs, "passes": m.passes, "fan_in": m.fan_in, "rows": m.rows,
                "intermediate_rows": m.intermediate_rows, "spill_s": m.spill_ns as f64 / 1e9,
                "intermediate_s": m.merge_ns as f64 / 1e9, "alignment_wait_s": wait.get().as_secs_f64(),
                "prepare_s": prepared.as_secs_f64(), "final_s": (started.elapsed()-prepared).as_secs_f64(),
                "encoders": if self.end_v3 { workers } else { 1 }
            }));
        }
        metrics.insert(
            "storage".to_owned(),
            serde_json::Value::String(
                match self.storage {
                    RnaStorage::V1 => "v1",
                    RnaStorage::V2 => "v2",
                }
                .to_owned(),
            ),
        );
        metrics.insert(
            "alignments".to_owned(),
            serde_json::Value::String(
                match self.alignments {
                    AlignmentPolicy::Primary => "primary",
                    AlignmentPolicy::All => "all",
                }
                .to_owned(),
            ),
        );
        metrics.insert(
            "on_missing_barcode".to_owned(),
            serde_json::Value::String(
                match self.on_missing_barcode {
                    MissingBarcodePolicy::Drop => "drop",
                    MissingBarcodePolicy::Error => "error",
                }
                .to_owned(),
            ),
        );
        metrics.insert(
            "sort_chunk_size".to_owned(),
            serde_json::Value::from(self.sort_chunk_size),
        );
        if let Some(path) = &sidecar_path {
            metrics.insert(
                "snv_sidecar".to_owned(),
                serde_json::Value::String(path.display().to_string()),
            );
            metrics.insert(
                "evidence_events".to_owned(),
                serde_json::Value::from(totals.evidence_events),
            );
            metrics.insert(
                "rows_with_evidence".to_owned(),
                serde_json::Value::from(totals.rows_with_evidence),
            );
            metrics.insert(
                "rows_missing_md".to_owned(),
                serde_json::Value::from(totals.rows_missing_md),
            );
            metrics.insert(
                "min_base_qual".to_owned(),
                serde_json::Value::from(self.min_base_qual),
            );
        }
        add_retention(&mut metrics, &retention);
        Ok(Some(OutputReport {
            name: "sc_rna_ucf".to_owned(),
            metrics: serde_json::Value::Object(metrics),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io;

    struct FailingWriter;

    impl Write for FailingWriter {
        fn write(&mut self, _buf: &[u8]) -> io::Result<usize> {
            Err(io::Error::new(
                io::ErrorKind::Other,
                "injected sidecar failure",
            ))
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn rna_evidence_line_is_tab_separated() {
        let mut buffer = Vec::new();
        write_rna_evidence_line(
            &mut buffer,
            7,
            &RnaEvent {
                read_pos: 3,
                ref_offset: 5,
                op: b'X',
                ref_base: b'T',
                read_base: b'C',
                qual: 37,
            },
        )
        .unwrap();
        assert_eq!(String::from_utf8(buffer).unwrap(), "7\t3\t5\tX\tT\tC\t37\n");
    }

    #[test]
    fn rejects_identical_ucf_and_snv_paths() {
        assert!(validate_output_paths(
            Path::new("results/sample.ucf"),
            Path::new("./results/./sample.ucf"),
        )
        .is_err());
    }

    #[test]
    fn sidecar_write_failure_is_returned() {
        let mut writer = FailingWriter;
        let error = write_sidecar_line(&mut writer, "fragment").unwrap_err();
        assert!(error.to_string().contains("injected sidecar failure"));
    }

    #[test]
    fn scatac_ucf_contract_pins_identity_coordinates_and_multiplicity() {
        assert_eq!(DEFAULT_SC_ATAC_SCHEMA_V2, "sc_atac_fragment_v2");
        let cell = CellInfoV2 {
            cell_id: 7,
            sample_id: "sample".into(),
            barcode: "AAAC".into(),
            cell_key: "sample:AAAC".into(),
            order_rank: None,
            tile_id: None,
        };
        let record = ScAtacRecordV2::new(3, 100, 150, cell.cell_id, 4, 0b101);
        assert_eq!(cell.cell_key, "sample:AAAC");
        assert_eq!(
            (record.chrom_id, record.start_bp, record.end_bp),
            (3, 100, 150)
        );
        assert_eq!((record.cell_id, record.multiplicity), (7, 4));
    }

    #[test]
    fn publishing_pair_rolls_back_if_main_publish_fails() {
        let directory = tempfile::tempdir().unwrap();
        let main_output = directory.path().join("main.ucf");
        let sidecar_output = directory.path().join("main.snv.tsv.zst");
        std::fs::create_dir(&main_output).unwrap();
        std::fs::write(&sidecar_output, b"old sidecar").unwrap();

        let (main_stage, sidecar_stage, publish_error) = {
            let mut main = AtomicOutput::new(&main_output).unwrap();
            let mut sidecar = AtomicOutput::new(&sidecar_output).unwrap();
            let main_stage = main.path().to_owned();
            let sidecar_stage = sidecar.path().to_owned();
            std::fs::write(sidecar.path(), b"new sidecar").unwrap();
            let publish_error = publish_output_pair(&mut main, Some(&mut sidecar)).unwrap_err();
            (main_stage, sidecar_stage, publish_error)
        };
        assert!(publish_error.to_string().contains("not a regular file"));
        assert!(main_output.is_dir());
        assert_eq!(std::fs::read(&sidecar_output).unwrap(), b"old sidecar");
        assert!(!main_stage.exists());
        assert!(!sidecar_stage.exists());
    }
}
