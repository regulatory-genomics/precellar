use anyhow::{ensure, Result};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HicRunConfig {
    pub input: Input,
    pub reference: Reference,
    pub output: Output,
    #[serde(default = "one")]
    pub threads: usize,
    #[serde(default)]
    pub hic: Options,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(tag = "kind", rename_all = "lowercase", deny_unknown_fields)]
pub enum Input {
    Fastq {
        r1: Vec<PathBuf>,
        #[serde(default)]
        r2: Vec<PathBuf>,
        #[serde(default)]
        sample: Option<String>,
    },
    Seqspec {
        path: PathBuf,
        #[serde(default = "dna")]
        modality: String,
        #[serde(default = "yes")]
        correct_barcodes: bool,
        #[serde(default)]
        sample: Option<String>,
    },
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Reference {
    pub path: PathBuf,
    #[serde(default)]
    pub fragments_bed: Option<PathBuf>,
    #[serde(default = "short_reads")]
    pub aligner: String,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Output {
    pub pairs: PathBuf,
    #[serde(default)]
    pub unique_only: bool,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Options {
    pub stitch: bool,
    pub cut: bool,
    pub enzymes: Vec<String>,
    pub min_frag_len: usize,
    pub min_mapq: u8,
    pub parse_mode: String,
    pub batch_size: usize,
    pub sort_run_records: usize,
    pub max_component_records: usize,
    pub dedup: bool,
    pub dedup_radius: u32,
    pub dedup_method: String,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            stitch: false,
            cut: false,
            enzymes: vec![],
            min_frag_len: 20,
            min_mapq: 10,
            parse_mode: "legacy".into(),
            batch_size: 4096,
            sort_run_records: 100_000,
            max_component_records: 1_000_000,
            dedup: true,
            dedup_radius: 3,
            dedup_method: "max".into(),
        }
    }
}

impl HicRunConfig {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            (1..=u16::MAX as usize).contains(&self.threads),
            "threads must be in 1..=65535"
        );
        ensure!(
            self.hic.batch_size > 0
                && self.hic.sort_run_records > 0
                && self.hic.max_component_records > 0
                && self.hic.min_frag_len > 0,
            "batch, sort, component and fragment limits must be positive"
        );
        ensure!(
            matches!(
                self.reference.aligner.as_str(),
                "minimap2-sr" | "minimap2-ont"
            ),
            "aligner must be minimap2-sr or minimap2-ont"
        );
        ensure!(
            matches!(
                self.hic.parse_mode.as_str(),
                "legacy" | "walk-sequential" | "walk-overlap" | "walk-expand"
            ),
            "unknown parse_mode"
        );
        ensure!(
            matches!(self.hic.dedup_method.as_str(), "max" | "sum"),
            "dedup_method must be max or sum"
        );
        ensure!(
            !self.hic.cut || !self.hic.enzymes.is_empty(),
            "cut requires enzymes"
        );
        ensure!(
            !self.hic.stitch || cfg!(feature = "hic-stitch"),
            "stitch requires a backend built with hic-stitch"
        );
        ensure!(
            self.reference.path.is_file(),
            "reference does not exist: {}",
            self.reference.path.display()
        );
        let parent = self
            .output
            .pairs
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        ensure!(
            parent.is_dir(),
            "output directory does not exist: {}",
            parent.display()
        );
        ensure!(!self.output.pairs.is_dir(), "pairs output is a directory");
        let destination = parent.canonicalize()?.join(
            self.output
                .pairs
                .file_name()
                .ok_or_else(|| anyhow::anyhow!("pairs output needs a filename"))?,
        );
        let check_source = |path: &Path| -> Result<()> {
            ensure!(path.is_file(), "input does not exist: {}", path.display());
            ensure!(
                path.canonicalize()? != destination,
                "output would overwrite an input"
            );
            Ok(())
        };
        check_source(&self.reference.path)?;
        if let Some(path) = &self.reference.fragments_bed {
            check_source(path)?;
        }
        match &self.input {
            Input::Fastq { r1, r2, sample } => {
                ensure!(!r1.is_empty(), "r1 must contain at least one file");
                ensure!(
                    r2.is_empty() || r1.len() == r2.len(),
                    "mate file counts differ"
                );
                for path in r1.iter().chain(r2) {
                    check_source(path)?;
                }
                validate_label(sample.as_deref())?;
            }
            Input::Seqspec {
                path,
                modality,
                sample,
                ..
            } => {
                check_source(path)?;
                validate_label(sample.as_deref())?;
                let assay = seqspec::Assay::from_path(path)?;
                let modality = modality.parse::<seqspec::Modality>()?;
                for read in assay.iter_reads(modality) {
                    for file in read.files.iter().flatten() {
                        if file.urltype == seqspec::UrlType::Local {
                            let url = if file.is_seqarc() {
                                file.url.split('#').next().unwrap_or(&file.url)
                            } else {
                                &file.url
                            };
                            check_source(Path::new(url))?;
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

pub(super) fn validate_label(label: Option<&str>) -> Result<()> {
    ensure!(
        !label.is_some_and(|s| s.contains(['\t', '\n', '\r'])),
        "sample contains a pairs delimiter"
    );
    Ok(())
}

#[derive(Debug, Default, Serialize)]
pub struct RunReport {
    pub molecules: u64,
    pub fragments: u64,
    pub contacts: u64,
    pub duplicates: u64,
    pub written: u64,
    pub discarded_molecules: u64,
    pub pair_types: std::collections::BTreeMap<String, u64>,
    pub hic_types: std::collections::BTreeMap<String, u64>,
    pub fastq: Option<serde_json::Value>,
}

fn one() -> usize {
    1
}
fn yes() -> bool {
    true
}
fn dna() -> String {
    "dna".into()
}
fn short_reads() -> String {
    "minimap2-sr".into()
}
