pub mod read;
pub mod region;
pub mod utils;

use indexmap::{IndexMap, IndexSet};
use log::{info, warn};
pub use read::{
    fastq_record_from_seqarc_group_stream, seqarc_selection_for_streams, FastqReader, File, Read,
    SegmentInfo, SegmentInfoElem, SeqArcContext, SeqArcReader, SplitError, Strand, UrlType,
};
pub use region::LibSpec;
pub use region::{Onlist, Region, RegionId, RegionType, SequenceType};

use anyhow::{anyhow, bail, Context, Result};
use serde::{Deserialize, Deserializer, Serialize};
use serde_yaml::{self, Value};
use std::collections::HashMap;
use std::path::Path;
use std::{
    fs,
    path::PathBuf,
    str::FromStr,
    sync::{Arc, RwLock},
};
use utils::rev_compl;

#[derive(Deserialize, Serialize, Debug, Copy, Clone, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
/// Determine the strandedness relationship between the R1 and the original RNA molecule
/// * Forward: R1's strandedness matches the original RNA molecule
/// * Reverse: R1's strandedness is the reverse complement of the original RNA molecule
/// * Unstranded: the assay may capture both strands equally, or strandedness is not applicable
pub enum ChemistryStrandedness {
    Forward,
    Reverse,
    Unstranded,
}

/// Assay type based on sequencing technology and read length
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum AssayType {
    /// Short-read sequencing (e.g., Illumina), usually < 500bp
    ShortRead,
    /// Long-read sequencing (e.g., PacBio, Nanopore), usually > 500bp
    LongRead,
}

/// Assay struct contains the information parsed from the sequence spec YAML file
#[derive(Deserialize, Serialize, Debug, Clone, PartialEq)]
pub struct Assay {
    #[serde(skip, default)]
    pub file: Option<PathBuf>,
    pub seqspec_version: String,
    pub assay_id: String,
    pub name: String,
    pub doi: String,
    pub date: String,
    pub description: String,
    pub modalities: Vec<Modality>,
    pub lib_struct: String,
    pub library_protocol: LibraryProtocol,
    pub library_kit: LibraryKit,
    pub sequence_protocol: SequenceProtocol,
    pub sequence_kit: SequenceKit,
    pub chemistry_strandedness: Option<ChemistryStrandedness>,
    pub sequence_spec: read::SeqSpec,
    pub library_spec: LibSpec,
}

/// Result of validating an [`Assay`] against seqspec structural and runtime rules.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ValidationReport {
    pub errors: Vec<String>,
    pub warnings: Vec<String>,
}

impl ValidationReport {
    pub fn is_valid(&self) -> bool {
        self.errors.is_empty()
    }
}

impl Assay {
    /// Parse and structurally validate an [`Assay`] from a YAML string.
    pub fn from_yaml_str(yaml_str: &str) -> Result<Self> {
        let assay: Assay = serde_yaml::from_str(yaml_str).context("Failed to parse YAML")?;
        assay.validate_structure()?;
        Ok(assay)
    }

    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let yaml_str = fs::read_to_string(&path)
            .with_context(|| format!("Failed to read file: {:?}", path.as_ref()))?;
        let mut assay = Self::from_yaml_str(&yaml_str)?;
        assay.file = Some(path.as_ref().to_path_buf());
        assay.normalize_all_paths();
        Ok(assay)
    }

    pub fn from_url(url: &str) -> Result<Self> {
        let yaml_str = reqwest::blocking::get(url)?.text()?;
        Self::from_yaml_str(&yaml_str)
    }

    /// Validate this assay against structural, read-linking, barcode, and
    /// long-read constraints without opening FASTQ files.
    ///
    /// When `check_files` is true, local FASTQ and whitelist paths are also
    /// verified to exist on disk.
    pub fn validate(&self, check_files: bool) -> ValidationReport {
        let mut report = ValidationReport::default();

        // 1. Modality & library_spec structure checks
        for modality in &self.modalities {
            let Some(top) = self.library_spec.get_modality(modality) else {
                report.errors.push(format!(
                    "modality '{}' is listed in modalities but missing from library_spec",
                    modality
                ));
                continue;
            };
            let top = top.read().unwrap();
            if top.sequence_type != SequenceType::Joined {
                report.errors.push(format!(
                    "top-level modality region '{}' must have sequence_type 'joined' (found '{:?}')",
                    top.region_id, top.sequence_type
                ));
            }
            let depth = top.get_nesting_depth();
            if depth != 1 {
                report.errors.push(format!(
                    "modality '{}' must have flat leaf child regions (nesting depth 1, found {})",
                    modality, depth
                ));
            }

            let modality_reads: Vec<&Read> = self
                .sequence_spec
                .values()
                .filter(|r| r.modality == *modality)
                .collect();
            let has_unstranded = modality_reads
                .iter()
                .any(|r| r.strand == Strand::Unstranded);
            let has_stranded = modality_reads
                .iter()
                .any(|r| r.strand != Strand::Unstranded);
            if has_unstranded && has_stranded {
                report.errors.push(format!(
                    "modality '{}' mixes unstranded (long-read) and pos/neg (short-read) reads",
                    modality
                ));
            }

            let target_indices: Vec<usize> = top
                .subregions
                .iter()
                .enumerate()
                .filter_map(|(i, r)| {
                    if r.read().unwrap().region_type.is_target() {
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect();
            if target_indices.is_empty() {
                let msg = format!(
                    "modality '{}' has no target region (cdna or gdna)",
                    modality
                );
                if has_unstranded {
                    report.errors.push(msg);
                } else {
                    report.warnings.push(msg);
                }
            } else if target_indices.len() > 1 {
                report.warnings.push(format!(
                    "modality '{}' has {} target regions; one target region is recommended",
                    modality,
                    target_indices.len()
                ));
            }

            // Child region checks
            for child_arc in &top.subregions {
                let child = child_arc.read().unwrap();
                if child.min_len > child.max_len {
                    report.errors.push(format!(
                        "region '{}' has min_len ({}) > max_len ({})",
                        child.region_id, child.min_len, child.max_len
                    ));
                }
                if child.sequence_type == SequenceType::Fixed {
                    if child.sequence.is_empty() {
                        report.errors.push(format!(
                            "fixed region '{}' has an empty sequence",
                            child.region_id
                        ));
                    } else if !(child.min_len as usize..=child.max_len as usize)
                        .contains(&child.sequence.len())
                    {
                        let msg = format!(
                            "fixed region '{}' sequence length ({}) is outside min_len..=max_len ({}..={})",
                            child.region_id,
                            child.sequence.len(),
                            child.min_len,
                            child.max_len
                        );
                        if child.region_type.is_sequencing_primer() {
                            report.warnings.push(msg);
                        } else {
                            report.errors.push(msg);
                        }
                    }
                }
                if child.region_type.is_barcode() {
                    if child.sequence_type != SequenceType::Onlist {
                        let msg = format!(
                            "barcode region '{}' has sequence_type '{:?}' instead of 'onlist'",
                            child.region_id, child.sequence_type
                        );
                        if has_unstranded {
                            report.errors.push(msg);
                        } else {
                            report.warnings.push(msg);
                        }
                    }
                    if child.onlist.is_none() {
                        let msg = format!(
                            "barcode region '{}' has no onlist whitelist configured",
                            child.region_id
                        );
                        if has_unstranded {
                            report.errors.push(msg);
                        } else {
                            report.warnings.push(msg);
                        }
                    }
                }
                if check_files {
                    if let Some(onlist) = &child.onlist {
                        if onlist.urltype == UrlType::Local
                            && !Path::new(&onlist.url).exists()
                        {
                            report.errors.push(format!(
                                "whitelist file for region '{}' does not exist: {}",
                                child.region_id, onlist.url
                            ));
                        }
                    }
                }
            }

            // Long-read fixed anchor length check (>= 12 bp per barcoded end)
            if has_unstranded && target_indices.len() == 1 {
                let t_idx = target_indices[0];
                let ends = [
                    ("5'", &top.subregions[..t_idx]),
                    ("3'", &top.subregions[t_idx + 1..]),
                ];
                for (end_name, slice) in ends {
                    let has_barcode = slice
                        .iter()
                        .any(|r| r.read().unwrap().region_type.is_barcode());
                    if has_barcode {
                        let fixed_bp: usize = slice
                            .iter()
                            .filter_map(|r| {
                                let r = r.read().unwrap();
                                if r.sequence_type == SequenceType::Fixed {
                                    Some(r.sequence.len())
                                } else {
                                    None
                                }
                            })
                            .sum();
                        if fixed_bp < 12 {
                            report.errors.push(format!(
                                "long-read modality '{}' {} end contains a barcode but only {} bp of fixed anchor sequence (at least 12 bp required)",
                                modality, end_name, fixed_bp
                            ));
                        }
                    }
                }
            }
        }

        // Check library_spec modalities not listed in top-level modalities
        for top_arc in self.library_spec.modalities() {
            let top = top_arc.read().unwrap();
            if let RegionType::Modality(m) = top.region_type {
                if !self.modalities.contains(&m) {
                    report.errors.push(format!(
                        "library_spec contains modality '{}' not listed in top-level modalities",
                        m
                    ));
                }
            }
        }

        // 2. Read-to-library linking checks
        for read in self.sequence_spec.values() {
            if !self.modalities.contains(&read.modality) {
                report.errors.push(format!(
                    "read '{}' references modality '{}' which is not in modalities",
                    read.read_id, read.modality
                ));
            }
            if read.min_len > read.max_len {
                report.errors.push(format!(
                    "read '{}' has min_len ({}) > max_len ({})",
                    read.read_id, read.min_len, read.max_len
                ));
            }
            if let Some(top) = self.library_spec.get_modality(&read.modality) {
                let top = top.read().unwrap();
                let primer = top
                    .subregions
                    .iter()
                    .find(|r| r.read().unwrap().region_id == read.primer_id);
                match primer {
                    None => report.errors.push(format!(
                        "read '{}' primer_id '{}' is not a direct child of modality '{}'",
                        read.read_id, read.primer_id, read.modality
                    )),
                    Some(p) => {
                        let p = p.read().unwrap();
                        if !p.region_type.is_sequencing_primer() {
                            report.errors.push(format!(
                                "read '{}' primer_id '{}' has region_type '{:?}', which is not a sequencing primer (required by get_segments)",
                                read.read_id, read.primer_id, p.region_type
                            ));
                        }
                    }
                }
            }
            if check_files {
                if let Some(files) = &read.files {
                    for f in files {
                        if f.urltype == UrlType::Local {
                            let path_str = f.url.split('#').next().unwrap_or(&f.url);
                            if !Path::new(path_str).exists() {
                                report.errors.push(format!(
                                    "input file for read '{}' does not exist: {}",
                                    read.read_id, f.url
                                ));
                            }
                        }
                    }
                }
            }
        }

        // 3. RNA strandedness check
        if self.modalities.contains(&Modality::RNA) && self.chemistry_strandedness.is_none() {
            report.warnings.push(
                "RNA modality has no chemistry_strandedness set; set it in the assay or pass strandedness= to GeneQuantificationSink".to_string(),
            );
        }

        report
    }

    /// Validate the assay structure
    pub fn validate_structure(&self) -> Result<()> {
        // Check each modality's nesting depth
        for modality in &self.modalities {
            if let Some(region) = self.library_spec.get_modality(modality) {
                let depth = region.read().unwrap().get_nesting_depth();
                if depth != 1 {
                    bail!(
                        "Invalid assay structure for modality {:?}: nesting depth must be exactly 2 levels (found {} levels)",
                        modality,
                        depth
                    );
                }
            }
        }
        Ok(())
    }

    /// Validate strand values for a modality that has been resolved as short-read.
    ///
    /// This check intentionally runs at workflow construction time, after the
    /// sequencing type is known, rather than while loading the assay. Loading a
    /// seqspec must not open or sample FASTQ inputs.
    pub fn validate_short_read_strands(&self, modality: &Modality) -> Result<()> {
        for read in self.sequence_spec.values() {
            if read.modality == *modality && read.strand == Strand::Unstranded {
                bail!(
                    "Read '{}' in short-read assay (modality: {:?}) cannot use strand=unstranded",
                    read.read_id,
                    modality
                );
            }
        }
        Ok(())
    }

    /// Return the modality if there is only one modality.
    pub fn modality(&self) -> Result<Modality> {
        if self.modalities.len() == 1 {
            Ok(self.modalities[0].clone())
        } else {
            bail!(
                "Multiple modalities found: {}",
                self.modalities
                    .iter()
                    .map(|x| x.to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
    }

    /// Normalize all paths in the sequence spec.
    /// This is used to bring relative paths to absolute paths.
    pub fn normalize_all_paths(&mut self) {
        if let Some(file) = &self.file {
            let base_dir = file.parent().unwrap();
            self.sequence_spec.values_mut().for_each(|read| {
                if let Some(files) = &mut read.files {
                    files.iter_mut().for_each(|file| {
                        if let Err(e) = file.normalize_path(base_dir) {
                            warn!("{}", e);
                        }
                    });
                }
            });
            self.library_spec.regions().for_each(|region| {
                if let Some(onlist) = &mut region.write().unwrap().onlist {
                    if let Err(e) = onlist.normalize_path(base_dir) {
                        warn!("{}", e);
                    }
                }
            });
        }
    }

    /// Unnormalize all paths in the sequence spec.
    /// This is used to bring absolute paths to relative paths.
    pub fn unnormalize_all_paths<P: AsRef<Path>>(&mut self, base_dir: P) {
        self.sequence_spec.values_mut().for_each(|read| {
            if let Some(files) = &mut read.files {
                files.iter_mut().for_each(|file| {
                    if let Err(e) = file.unnormalize_path(base_dir.as_ref()) {
                        warn!("Failed to unnormalize path: {}", e);
                    }
                });
            }
        });
        self.library_spec.regions().for_each(|region| {
            if let Some(onlist) = &mut region.write().unwrap().onlist {
                if let Err(e) = onlist.unnormalize_path(base_dir.as_ref()) {
                    warn!("Failed to unnormalize path: {}", e);
                }
            }
        });
    }

    /// Add default Illumina reads to the sequence spec.
    pub fn add_illumina_reads(
        &mut self,
        modality: Modality,
        read_len: usize,
        forward_strand_workflow: bool,
    ) -> Result<()> {
        fn advance_until(
            iterator: &mut std::slice::Iter<'_, Arc<RwLock<Region>>>,
            f: fn(&Region) -> bool,
        ) -> Option<(Arc<RwLock<Region>>, Vec<Arc<RwLock<Region>>>)> {
            let mut regions = Vec::new();
            for next_region in iterator.by_ref() {
                let r = next_region.read().unwrap();
                if f(&r) {
                    return Some((next_region.clone(), regions));
                } else {
                    regions.push(next_region.clone());
                }
            }
            None
        }

        fn get_length(regions: &[Arc<RwLock<Region>>], reverse: bool) -> usize {
            if reverse {
                regions
                    .iter()
                    .skip_while(|region| {
                        region.read().unwrap().sequence_type == SequenceType::Fixed
                    })
                    .map(|region| region.read().unwrap().len().unwrap() as usize)
                    .sum()
            } else {
                regions
                    .iter()
                    .rev()
                    .skip_while(|region| {
                        region.read().unwrap().sequence_type == SequenceType::Fixed
                    })
                    .map(|region| region.read().unwrap().len().unwrap() as usize)
                    .sum()
            }
        }

        fn is_read1(region: &Region) -> bool {
            region.region_type == RegionType::NexteraRead1
                || region.region_type == RegionType::TruseqRead1
        }

        fn is_read2(region: &Region) -> bool {
            region.region_type == RegionType::NexteraRead2
                || region.region_type == RegionType::TruseqRead2
        }

        fn is_p5(region: &Region) -> bool {
            region.region_type == RegionType::IlluminaP5
        }

        fn is_p7(region: &Region) -> bool {
            region.region_type == RegionType::IlluminaP7
        }

        self.delete_all_reads(modality);
        let regions = self
            .library_spec
            .get_modality(&modality)
            .ok_or_else(|| anyhow!("Modality not found: {:?}", modality))?
            .clone();
        let regions = regions.read().unwrap();
        let mut sub_regions = regions.subregions.iter();
        while let Some(current_region) = sub_regions.next() {
            let current_region = current_region.read().unwrap();
            if is_p5(&current_region) {
                if let Some((next_region, acc)) = advance_until(&mut sub_regions, is_read1) {
                    let next_region = next_region.read().unwrap();
                    self.update_read::<PathBuf>(
                        &format!("{}-R1", modality),
                        Some(modality),
                        Some(&next_region.region_id),
                        Some(false),
                        None,
                        Some(read_len),
                        Some(read_len),
                        false,
                        true,
                        1000,
                    )?;
                    if forward_strand_workflow {
                        let acc_len = get_length(acc.as_slice(), false);
                        if acc_len > 0 {
                            self.update_read::<PathBuf>(
                                &format!("{}-I2", modality),
                                Some(modality),
                                Some(&current_region.region_id),
                                Some(false),
                                None,
                                Some(acc_len),
                                Some(acc_len),
                                false,
                                true,
                                1000,
                            )?;
                        }
                    } else {
                        let acc_len = get_length(acc.as_slice(), true);
                        if acc_len > 0 {
                            self.update_read::<PathBuf>(
                                &format!("{}-I2", modality),
                                Some(modality),
                                Some(&next_region.region_id),
                                Some(true),
                                None,
                                Some(acc_len),
                                Some(acc_len),
                                false,
                                true,
                                1000,
                            )?;
                        }
                    }
                }
            } else if is_read2(&current_region) {
                if let Some((_, acc)) = advance_until(&mut sub_regions, is_p7) {
                    let acc_len = get_length(acc.as_slice(), false);
                    self.update_read::<PathBuf>(
                        &format!("{}-R2", modality),
                        Some(modality),
                        Some(&current_region.region_id),
                        Some(true),
                        None,
                        Some(read_len),
                        Some(read_len),
                        false,
                        true,
                        1000,
                    )?;
                    if acc_len > 0 {
                        self.update_read::<PathBuf>(
                            &format!("{}-I1", modality),
                            Some(modality),
                            Some(&current_region.region_id),
                            Some(false),
                            None,
                            Some(acc_len),
                            Some(acc_len),
                            false,
                            true,
                            1000,
                        )?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Add a default unstranded long-read entry to the sequence spec.
    ///
    /// Existing reads for `modality` are removed first. When `primer_id` is not
    /// provided, the first sequencing-primer child region before the target
    /// region is selected.
    pub fn add_long_reads(
        &mut self,
        modality: Modality,
        min_len: u32,
        primer_id: Option<&str>,
        read_id: Option<&str>,
    ) -> Result<()> {
        let top = self
            .library_spec
            .get_modality(&modality)
            .ok_or_else(|| anyhow!("Modality not found: {:?}", modality))?
            .clone();
        let top = top.read().unwrap();
        if top.subregions.is_empty() {
            bail!("Modality '{}' has no child regions", modality);
        }

        let target_idx = top
            .subregions
            .iter()
            .position(|r| r.read().unwrap().region_type.is_target());
        let before_target = match target_idx {
            Some(idx) => &top.subregions[..idx],
            None => &top.subregions[..],
        };

        let resolved_primer = if let Some(pid) = primer_id {
            let found = top
                .subregions
                .iter()
                .find(|r| r.read().unwrap().region_id == pid);
            match found {
                None => bail!(
                    "primer_id '{}' is not a direct child of modality '{}'",
                    pid,
                    modality
                ),
                Some(r) => {
                    let r = r.read().unwrap();
                    if !r.region_type.is_sequencing_primer() {
                        bail!(
                            "primer_id '{}' has region_type '{:?}', which is not a sequencing primer",
                            pid,
                            r.region_type
                        );
                    }
                    pid.to_string()
                }
            }
        } else {
            before_target
                .iter()
                .find(|r| r.read().unwrap().region_type.is_sequencing_primer())
                .ok_or_else(|| {
                    anyhow!(
                        "No sequencing primer region found before target in modality '{}'; add a custom_primer region or pass primer_id explicitly",
                        modality
                    )
                })?
                .read()
                .unwrap()
                .region_id
                .clone()
        };

        self.delete_all_reads(modality);
        let rid = read_id
            .map(str::to_string)
            .unwrap_or_else(|| format!("{}-R1", modality));
        self.sequence_spec.insert(
            rid.clone(),
            Read {
                read_id: rid,
                name: Some("Read 1".to_string()),
                modality,
                primer_id: resolved_primer,
                min_len,
                max_len: i32::MAX as u32,
                strand: Strand::Unstranded,
                files: None,
            },
        );
        Ok(())
    }

    /// Update fields of an existing region in `library_spec`.
    #[allow(clippy::too_many_arguments)]
    pub fn update_region(
        &mut self,
        region_id: &str,
        min_len: Option<u32>,
        max_len: Option<u32>,
        sequence: Option<&str>,
        sequence_type: Option<SequenceType>,
        name: Option<&str>,
        onlist: Option<&str>,
        reverse_complement: Option<bool>,
    ) -> Result<()> {
        let region_arc = self
            .library_spec
            .get(region_id)
            .ok_or_else(|| anyhow!("Region not found: {}", region_id))?
            .clone();
        let mut region = region_arc.write().unwrap();
        let mut updated = region.clone();

        if let Some(st) = sequence_type {
            updated.sequence_type = st;
        }
        if let Some(n) = name {
            updated.name = n.to_string();
        }
        if let Some(seq) = sequence {
            updated.sequence = seq.to_string();
            if updated.sequence_type == SequenceType::Fixed
                && min_len.is_none()
                && max_len.is_none()
            {
                let len = seq.len() as u32;
                updated.min_len = len;
                updated.max_len = len;
            }
        }
        if let Some(lo) = min_len {
            updated.min_len = lo;
        }
        if let Some(hi) = max_len {
            updated.max_len = hi;
        }
        if let Some(wl) = onlist {
            let rc = reverse_complement
                .unwrap_or_else(|| updated.onlist.as_ref().map(|o| o.rc).unwrap_or(false));
            updated.onlist = Some(Onlist::from_location(wl, rc));
            if updated.region_type.is_barcode() && sequence_type.is_none() {
                updated.sequence_type = SequenceType::Onlist;
            }
        } else if let Some(rc) = reverse_complement {
            let Some(existing) = updated.onlist.as_mut() else {
                bail!(
                    "Region '{}' has no onlist; pass onlist= to configure a whitelist",
                    region_id
                );
            };
            existing.rc = rc;
        }
        if updated.min_len > updated.max_len {
            bail!(
                "Region '{}' has min_len ({}) > max_len ({})",
                region_id,
                updated.min_len,
                updated.max_len
            );
        }
        *region = updated;
        Ok(())
    }

    /// Update read information. If the read does not exist, it will be created.
    pub fn update_read<P: AsRef<Path>>(
        &mut self,
        read_id: &str,
        modality: Option<Modality>,
        primer_id: Option<&str>,
        is_reverse: Option<bool>,
        fastqs: Option<&[P]>,
        min_len: Option<usize>,
        max_len: Option<usize>,
        compute_md5: bool,
        infer_read_length: bool,
        infer_read_length_sample: usize,
    ) -> Result<()> {
        let mut read_buffer = if let Some(r) = self.sequence_spec.get(read_id) {
            r.clone()
        } else {
            assert!(
                modality.is_some(),
                "modality must be provided for a new read"
            );
            assert!(
                primer_id.is_some(),
                "primer_id must be provided for a new read"
            );
            assert!(
                is_reverse.is_some(),
                "is_reverse must be provided for a new read"
            );
            Read {
                read_id: read_id.to_string(),
                ..Default::default()
            }
        };

        if let Some(rev) = is_reverse {
            read_buffer.strand = if rev { Strand::Neg } else { Strand::Pos };
        }
        if let Some(modality) = modality {
            read_buffer.modality = modality;
        }
        if let Some(primer_id) = primer_id {
            read_buffer.primer_id = primer_id.to_string();
        }
        if let Some(fastq) = fastqs {
            read_buffer.files = Some(
                fastq
                    .iter()
                    .map(|f| File::from_fastq(f, compute_md5))
                    .collect::<Result<Vec<File>>>()?,
            );
        }

        // Setting min_len and max_len
        if (min_len.is_none() || max_len.is_none()) && infer_read_length {
            let len = read_buffer.infer_length(infer_read_length_sample)?;
            let len_str = if len.start == len.end {
                format!("{}", len.start)
            } else {
                format!("{}-{}", len.start, len.end)
            };
            info!(
                "The read length of {} was inferred to be {}.",
                read_id, len_str
            );
            read_buffer.min_len = min_len.unwrap_or(len.start) as u32;
            read_buffer.max_len = max_len.unwrap_or(len.end) as u32;
        } else {
            read_buffer.min_len = min_len.unwrap_or(0) as u32;
            read_buffer.max_len = max_len.unwrap_or(0) as u32;
        }

        // Data checks moved to the pipeline: precellar-core runs a sampling
        // smoke test when a FastqPlan is built. The old verify() check only
        // fits short-read layouts and misreports long-read data.
        // self.verify(&read_buffer, infer_read_length_sample)?;
        if let Some(region) = self.library_spec.get(&read_buffer.primer_id) {
            if !region.read().unwrap().region_type.is_sequencing_primer() {
                warn!(
                    "primer_id '{}' is not a sequencing primer (type: {:?}). This will cause errors. If you are sure this is what you want, please change region_type to custom_primer.",
                    read_buffer.primer_id,
                    region.read().unwrap().region_type
                );
            }
        }
        self.sequence_spec.insert(read_id.to_string(), read_buffer);

        Ok(())
    }

    pub fn delete_read(&mut self, read_id: &str) -> Option<Read> {
        self.sequence_spec.shift_remove(read_id)
    }

    pub fn delete_all_reads(&mut self, modality: Modality) {
        let ids: Vec<_> = self
            .iter_reads(modality)
            .map(|read| read.read_id.to_string())
            .collect();
        ids.into_iter().for_each(|id| {
            self.delete_read(&id);
        });
    }

    pub fn delete_region(&mut self, region_id: &str) -> Result<()> {
        self.library_spec = self.library_spec.delete_region(region_id)?;
        Ok(())
    }

    /// Get the index of atomic regions contained within each read in the sequence spec.
    pub fn get_segments_by_modality(
        &self,
        modality: Modality,
    ) -> impl Iterator<Item = (&Read, SegmentInfo)> {
        self.sequence_spec.values().filter_map(move |read| {
            if read.modality == modality {
                let parent_region_index = self
                    .get_segments(&read.read_id)
                    .unwrap_or_else(|| panic!("Cannot find index for Read: {}", read.read_id));
                Some((read, parent_region_index))
            } else {
                None
            }
        })
    }

    /// Get atomic regions of a read in the sequence spec.
    pub fn get_segments(&self, read_id: &str) -> Option<SegmentInfo> {
        let read = self.sequence_spec.get(read_id)?;
        let library_parent_region = self.library_spec.get_parent(&read.primer_id)?;
        let segments = read.get_segments(&library_parent_region.read().unwrap(), true)?;
        // We truncate the segments to the max_len of the read because otherwise
        // all segments will contain barcodes and cause issues in barcode counting step.
        Some(segments)
    }

    /// Return the barcode-whitelist map for a given modality.
    pub fn get_whitelists(&self, modality: Modality) -> IndexMap<RegionId, IndexSet<Vec<u8>>> {
        let regions = self
            .library_spec
            .get_modality(&modality)
            .expect(&format!("modality not found: {}", &modality))
            .read()
            .unwrap();
        regions
            .subregions
            .iter()
            .filter_map(|region| {
                let r = region.read().unwrap();
                if r.region_type.is_barcode() {
                    let id = r.region_id.to_string();
                    if r.sequence_type == SequenceType::Onlist {
                        if let Some(onlist) = r.onlist.as_ref() {
                            Some((id, onlist.read().unwrap()))
                        } else {
                            info!("Barcode region '{}' does not have a whitelist", id);
                            Some((id, IndexSet::new()))
                        }
                    } else {
                        Some((id, IndexSet::new()))
                    }
                } else {
                    None
                }
            })
            .collect()
    }

    pub fn iter_reads(&self, modality: Modality) -> impl Iterator<Item = &Read> {
        self.sequence_spec
            .values()
            .filter(move |read| read.modality == modality)
    }

    /// Verify reads in the sequence spec.
    ///
    /// Superseded by the sampling smoke test that `FastqPlan::build` runs in
    /// precellar-core. Kept for reference; not called.
    #[allow(dead_code)]
    fn verify(&self, read: &Read, sample_size: usize) -> Result<()> {
        let region = self
            .library_spec
            .get_parent(&read.primer_id)
            .ok_or_else(|| anyhow!("Primer not found: {}", read.primer_id))?;
        // Check if the primer exists
        if let Some(segment_info) = read.get_segments(&region.read().unwrap(), true) {
            if let Some(mut reader) = read.open() {
                let mut onlists = HashMap::new();
                let mut total_reads = 0;
                let mut invalid = 0;
                reader.records().take(sample_size).try_for_each(|record| {
                    total_reads += 1;
                    if let Ok(segments) = segment_info.split_with_tolerance(&record?, 0.2, 0.2) {
                        segments.iter().for_each(|segment| {
                            if segment.is_barcode() {
                                let id = segment.region_id();
                                if let Some((onlist, n_matched)) =
                                    onlists.entry(id.to_string()).or_insert_with(|| {
                                        let region = self.library_spec.get(id)?;
                                        Some((
                                            region.read().unwrap().onlist.as_ref()?.read().unwrap(),
                                            0,
                                        ))
                                    })
                                {
                                    let seq_in_onlist = if segment_info.is_reverse() {
                                        onlist.contains(&rev_compl(segment.seq))
                                    } else {
                                        onlist.contains(segment.seq)
                                    };
                                    if seq_in_onlist {
                                        *n_matched += 1;
                                    }
                                }
                            }
                        });
                    } else {
                        invalid += 1;
                    }
                    anyhow::Ok(())
                })?;

                let percent_valid = (total_reads - invalid) as f64 / total_reads as f64 * 100.0;
                if percent_valid < 50.0 {
                    warn!(
                        "Read '{}' has low percentage of valid records. \
                    Percentage of valid records: {:.2}%",
                        read.read_id, percent_valid
                    );
                }

                onlists.drain().for_each(|(region_id, x)| {
                    if let Some((_, n_matched)) = x {
                        let percent_matched = n_matched as f64 / total_reads as f64 * 100.0;
                        if percent_matched < 50.0 {
                            warn!(
                                "Read '{}' has low percentage of matched records for region '{}'. \
                            Percentage of matched records: {:.2}%",
                                read.read_id, region_id, percent_matched
                            );
                        }
                    }
                });
            }
        }
        Ok(())
    }

    /// Detect assay type by reading first 1000 records and calculating average read length
    pub fn detect_assay_type(&self, modality: &Modality) -> Result<AssayType> {
        const SAMPLE_SIZE: usize = 1000;
        const LENGTH_THRESHOLD: f64 = 500.0;

        // Sample the target-bearing read so index/barcode-only reads cannot
        // determine the assay type for the selected modality.
        let (read, _segment_info) = self
            .get_segments_by_modality(*modality)
            .find(|(_, segment_info)| {
                segment_info
                    .iter()
                    .any(|segment| segment.region_type.is_target())
            })
            .ok_or_else(|| anyhow!("No target-bearing Read found for modality: {:?}", modality))?;
        // Sample raw record lengths without min_len filtering so a stale min_len
        // cannot discard the entire file before assay type is detected.
        let mut reader = read
            .try_open()?
            .ok_or_else(|| anyhow!("Failed to open FASTQ file for modality: {:?}", modality))?;

        let mut total_length = 0usize;
        let mut read_count = 0usize;
        let mut record = noodles_fastq::Record::default();

        // Read up to SAMPLE_SIZE records
        while read_count < SAMPLE_SIZE {
            match reader.read_record_unchecked(&mut record) {
                Ok(0) => break, // EOF
                Ok(_) => {
                    total_length += record.sequence().len();
                    read_count += 1;
                }
                Err(e) => return Err(anyhow!("Error reading FASTQ record: {}", e)),
            }
        }

        if read_count == 0 {
            return Err(anyhow!("No reads found in FASTQ file"));
        }

        let average_length = total_length as f64 / read_count as f64;

        if average_length >= LENGTH_THRESHOLD {
            Ok(AssayType::LongRead)
        } else {
            Ok(AssayType::ShortRead)
        }
    }
}

#[derive(Serialize, Debug, Copy, Clone, PartialEq, Eq, Hash)]
#[serde(rename_all = "lowercase")]
pub enum Modality {
    DNA,
    RNA,
    Tag,
    Protein,
    ATAC,
    Crispr,
    Spatial,
}

impl Modality {
    pub fn from_str_case_insensitive(s: &str) -> Option<Self> {
        match s.to_uppercase().as_str() {
            "RNA" => Some(Modality::RNA),
            "ATAC" => Some(Modality::ATAC),
            "PROTEIN" => Some(Modality::Protein),
            "DNA" => Some(Modality::DNA),
            "TAG" => Some(Modality::Tag),
            "CRISPR" => Some(Modality::Crispr),
            "SPATIAL" => Some(Modality::Spatial),
            _ => None,
        }
    }
}
impl<'de> Deserialize<'de> for Modality {
    fn deserialize<D>(deserializer: D) -> Result<Modality, D::Error>
    where
        D: Deserializer<'de>,
    {
        let value = Value::deserialize(deserializer)?;
        match value {
            Value::String(s) => Modality::from_str(&s).map_err(serde::de::Error::custom),
            _ => Err(serde::de::Error::custom(format!(
                "invalid value: {:?}",
                value
            ))),
        }
    }
}

impl FromStr for Modality {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self> {
        match s.to_lowercase().as_str() {
            "dna" => Ok(Modality::DNA),
            "rna" => Ok(Modality::RNA),
            "tag" => Ok(Modality::Tag),
            "protein" => Ok(Modality::Protein),
            "atac" => Ok(Modality::ATAC),
            "crispr" => Ok(Modality::Crispr),
            "spatial" => Ok(Modality::Spatial),
            _ => bail!("Invalid modality: {}", s),
        }
    }
}

impl std::fmt::Display for Modality {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let s = match self {
            Modality::DNA => "dna",
            Modality::RNA => "rna",
            Modality::Tag => "tag",
            Modality::Protein => "protein",
            Modality::ATAC => "atac",
            Modality::Crispr => "crispr",
            Modality::Spatial => "spatial",
        };
        write!(f, "{}", s)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum LibraryProtocol {
    Standard(String),
    Custom(Vec<ProtocolItem>),
}

#[derive(Deserialize, Serialize, Clone, Debug, PartialEq)]
pub struct ProtocolItem {
    pub protocol_id: String,
    pub name: Option<String>,
    pub modality: Modality,
}

impl<'de> Deserialize<'de> for LibraryProtocol {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let value = Value::deserialize(deserializer)?;
        match value {
            Value::String(s) => Ok(LibraryProtocol::Standard(s)),
            Value::Sequence(seq) => {
                let items = seq
                    .into_iter()
                    .map(|item| serde_yaml::from_value(item).unwrap())
                    .collect::<Vec<ProtocolItem>>();
                Ok(LibraryProtocol::Custom(items))
            }
            _ => Err(serde::de::Error::custom(format!(
                "invalid value: {:?}",
                value
            ))),
        }
    }
}

impl Serialize for LibraryProtocol {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::ser::Serializer,
    {
        match self {
            LibraryProtocol::Standard(s) => s.serialize(serializer),
            LibraryProtocol::Custom(items) => items.serialize(serializer),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum LibraryKit {
    Standard(String),
    Custom(Vec<KitItem>),
}

#[derive(Deserialize, Serialize, Clone, Debug, PartialEq)]
pub struct KitItem {
    pub kit_id: String,
    pub name: Option<String>,
    pub modality: Modality,
}

impl<'de> Deserialize<'de> for LibraryKit {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let value = Value::deserialize(deserializer)?;
        match value {
            Value::String(s) => Ok(LibraryKit::Standard(s)),
            Value::Sequence(seq) => {
                let items = seq
                    .into_iter()
                    .map(|item| serde_yaml::from_value(item).unwrap())
                    .collect::<Vec<KitItem>>();
                Ok(LibraryKit::Custom(items))
            }
            _ => Err(serde::de::Error::custom(format!(
                "invalid value: {:?}",
                value
            ))),
        }
    }
}

impl Serialize for LibraryKit {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::ser::Serializer,
    {
        match self {
            LibraryKit::Standard(s) => s.serialize(serializer),
            LibraryKit::Custom(items) => items.serialize(serializer),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum SequenceProtocol {
    Custom(Vec<ProtocolItem>),
    Standard(String),
}

impl<'de> Deserialize<'de> for SequenceProtocol {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let value = Value::deserialize(deserializer)?;
        match value {
            Value::String(s) => Ok(SequenceProtocol::Standard(s)),
            Value::Sequence(seq) => {
                let items = seq
                    .into_iter()
                    .map(|item| serde_yaml::from_value(item).unwrap())
                    .collect::<Vec<ProtocolItem>>();
                Ok(SequenceProtocol::Custom(items))
            }
            _ => Err(serde::de::Error::custom(format!(
                "invalid value: {:?}",
                value
            ))),
        }
    }
}

impl Serialize for SequenceProtocol {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::ser::Serializer,
    {
        match self {
            SequenceProtocol::Standard(s) => s.serialize(serializer),
            SequenceProtocol::Custom(items) => items.serialize(serializer),
        }
    }
}

#[derive(Debug, PartialEq, Clone)]
pub enum SequenceKit {
    Standard(String),
    Custom(Vec<KitItem>),
}

impl<'de> Deserialize<'de> for SequenceKit {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let value = Value::deserialize(deserializer)?;
        match value {
            Value::String(s) => Ok(SequenceKit::Standard(s)),
            Value::Sequence(seq) => {
                let items = seq
                    .into_iter()
                    .map(|item| serde_yaml::from_value(item).unwrap())
                    .collect::<Vec<KitItem>>();
                Ok(SequenceKit::Custom(items))
            }
            _ => Err(serde::de::Error::custom(format!(
                "invalid value: {:?}",
                value
            ))),
        }
    }
}

impl Serialize for SequenceKit {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::ser::Serializer,
    {
        match self {
            SequenceKit::Standard(s) => s.serialize(serializer),
            SequenceKit::Custom(items) => items.serialize(serializer),
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn spatial_modality_roundtrip() {
        let modality = super::Modality::from_str_case_insensitive("SPATIAL")
            .expect("spatial modality must parse");
        assert_eq!(modality.to_string(), "spatial");
        let yaml = serde_yaml::to_string(&modality).unwrap();
        assert_eq!(
            serde_yaml::from_str::<super::Modality>(&yaml).unwrap(),
            modality
        );
    }

    #[test]
    fn spatial_template_extracts_only_cid_umi_and_one_target() -> anyhow::Result<()> {
        let assay = super::Assay::from_path("../skills/precellar-usage/templates/stereo_seq_cid25_umi10.yaml")?;
        for (read, info) in assay.get_segments_by_modality(super::Modality::Spatial) {
            let len = read.min_len as usize;
            let record =
                noodles_fastq::Record::new(Default::default(), vec![b'C'; len], vec![b'I'; len]);
            let segments = info.split(&record)?;
            if read.read_id == "R1" {
                assert_eq!(
                    segments
                        .iter()
                        .filter(|s| s.is_barcode())
                        .map(|s| s.seq.len())
                        .collect::<Vec<_>>(),
                    [25]
                );
                assert_eq!(
                    segments
                        .iter()
                        .filter(|s| s.is_umi())
                        .map(|s| s.seq.len())
                        .collect::<Vec<_>>(),
                    [10]
                );
                assert!(!segments.iter().any(|s| s.contains_target()));
            } else {
                assert_eq!(
                    segments
                        .iter()
                        .filter(|s| s.contains_target())
                        .map(|s| s.seq.len())
                        .collect::<Vec<_>>(),
                    [100]
                );
                assert!(!segments.iter().any(|s| s.is_barcode() || s.is_umi()));
            }
        }
        Ok(())
    }
    use super::*;

    const YAML_FILE: &str = "data/10x_rna_atac.yaml";
    const YAML_FILE_2: &str = "data/smartseq2.yaml";
    const YAML_FILE_3: &str = "data/test_deep_nested.yaml";

    #[test]
    fn test_parse() {
        let yaml_str = fs::read_to_string(YAML_FILE).expect("Failed to read file");
        let assay: Assay = serde_yaml::from_str(&yaml_str).expect("Failed to parse YAML");

        println!("{:?}", assay);
    }

    #[test]
    fn test_serialize() {
        fn se_de(yaml_str: &str) {
            let assay: Assay = serde_yaml::from_str(yaml_str).expect("Failed to parse YAML");
            let yaml_str_ = serde_yaml::to_string(&assay).unwrap();
            let assay_ = serde_yaml::from_str(&yaml_str_).expect("Failed to parse YAML");
            assert_eq!(assay, assay_);
        }

        se_de(&fs::read_to_string(YAML_FILE).expect("Failed to read file"));
    }

    #[test]
    fn test_index() {
        let yaml_str = fs::read_to_string(YAML_FILE_2).expect("Failed to read file");
        let assay: Assay = serde_yaml::from_str(&yaml_str).expect("Failed to parse YAML");
        for (read, index) in assay.get_segments_by_modality(Modality::RNA) {
            eprintln!(
                "{}: {:?}",
                read.read_id,
                index
                    .iter()
                    .map(|x| (x.region_type, x.len.clone()))
                    .collect::<Vec<_>>()
            );
        }
        for (read, index) in assay.get_segments_by_modality(Modality::ATAC) {
            println!(
                "{}: {:?}",
                read.read_id,
                index
                    .iter()
                    .map(|x| (x.region_type, x.len.clone()))
                    .collect::<Vec<_>>()
            );
        }
        for (read, index) in assay.get_segments_by_modality(Modality::Protein) {
            println!(
                "{}: {:?}",
                read.read_id,
                index
                    .iter()
                    .map(|x| (x.region_type, x.len.clone()))
                    .collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn test_case_insensitive_yaml() {
        // Test YAML with different cases
        let yaml = r#"
region_id: "test_region"
region_type: "BARCODE"  # uppercase
name: "Test Region"
sequence_type: "fixed"
sequence: "ACGT"
min_len: 4
max_len: 4
regions: []
"#;
        let region: Region = serde_yaml::from_str(yaml).expect("Failed to parse YAML");
        assert_eq!(region.region_type, RegionType::Barcode);

        // Test mixed case
        let yaml = r#"
region_id: "test_region"
region_type: "TruSeq_Read1"  # mixed case
name: "Test Region"
sequence_type: "fixed"
sequence: "ACGT"
min_len: 4
max_len: 4
regions: []
"#;
        let region: Region = serde_yaml::from_str(yaml).expect("Failed to parse YAML");
        assert_eq!(region.region_type, RegionType::TruseqRead1);
    }

    #[test]
    fn test_get_segments_by_modality() {
        let yaml_str = fs::read_to_string(YAML_FILE_2).expect("Failed to read file");
        let assay: Assay = serde_yaml::from_str(&yaml_str).expect("Failed to parse YAML");

        // Test RNA modality segments
        let rna_segments: Vec<_> = assay
            .get_segments_by_modality(Modality::RNA)
            .map(|(read, info)| {
                (
                    read.read_id.clone(),
                    info.iter()
                        .map(|seg| (seg.region_id.clone(), seg.region_type, seg.len.clone()))
                        .collect::<Vec<_>>(),
                )
            })
            .collect();

        // Print detailed segment information for debugging
        println!("\nRNA Segments:");
        for (read_id, segments) in &rna_segments {
            println!("Read {}", read_id);
            for (region_id, region_type, range) in segments {
                println!(
                    "  - Region: {}, Type: {:?}, Range: {:?}",
                    region_id, region_type, range
                );
            }
        }

        // Test ATAC modality segments
        let atac_segments: Vec<_> = assay
            .get_segments_by_modality(Modality::ATAC)
            .map(|(read, info)| {
                (
                    read.read_id.clone(),
                    info.iter()
                        .map(|seg| (seg.region_id.clone(), seg.region_type, seg.len.clone()))
                        .collect::<Vec<_>>(),
                )
            })
            .collect();

        println!("\nATAC Segments:");
        for (read_id, segments) in &atac_segments {
            println!("Read {}", read_id);
            for (region_id, region_type, range) in segments {
                println!(
                    "  - Region: {}, Type: {:?}, Range: {:?}",
                    region_id, region_type, range
                );
            }
        }

        // Add assertions to verify expected segments
        // Example assertions (adjust according to your expected values):
        assert!(!rna_segments.is_empty(), "Should have RNA segments");
        //assert!(!atac_segments.is_empty(), "Should have ATAC segments");

        // Verify specific RNA read segments
        if let Some(rna_read) = rna_segments.iter().find(|(id, _)| id == "RNA R1") {
            let segments = &rna_read.1;
            assert!(!segments.is_empty(), "RNA-R1 should have segments");
            // Add more specific assertions about the segments
        }
    }

    #[test]
    fn test_assay_nesting_validation() {
        // Helper function to print region structure
        fn print_region_structure(region: &Region, indent: usize) {
            let indent_str = " ".repeat(indent);
            println!(
                "{}Region: {} (Type: {:?})",
                indent_str, region.region_id, region.region_type
            );
            for subregion in &region.subregions {
                print_region_structure(&subregion.read().unwrap(), indent + 2);
            }
        }

        println!("\nTesting YAML_FILE (expected valid):");
        let yaml_str = fs::read_to_string(YAML_FILE).expect("Failed to read file");
        let result = serde_yaml::from_str::<Assay>(&yaml_str)
            .context("Failed to parse valid YAML")
            .map(|assay| {
                println!("Structure for each modality in YAML_FILE:");
                for modality in &assay.modalities {
                    println!("\nModality: {:?}", modality);
                    if let Some(region) = assay.library_spec.get_modality(modality) {
                        print_region_structure(&region.read().unwrap(), 2);
                        let depth = region.read().unwrap().get_nesting_depth();
                        println!("Total nesting depth: {}", depth);
                    }
                }
                assay
            })
            .and_then(|assay| {
                assay.validate_structure()?;
                Ok(assay)
            });
        assert!(
            result.is_ok(),
            "YAML_FILE should have valid nesting depth (2 levels)"
        );

        println!("\nTesting YAML_FILE_3 (expected invalid):");
        let yaml_str3 = fs::read_to_string(YAML_FILE_3).expect("Failed to read file");
        let result = serde_yaml::from_str::<Assay>(&yaml_str3)
            .context("Failed to parse invalid YAML")
            .map(|assay| {
                println!("Structure for each modality in YAML_FILE_3:");
                for modality in &assay.modalities {
                    println!("\nModality: {:?}", modality);
                    if let Some(region) = assay.library_spec.get_modality(modality) {
                        print_region_structure(&region.read().unwrap(), 2);
                        let depth = region.read().unwrap().get_nesting_depth();
                        println!("Total nesting depth: {}", depth);
                    }
                }
                assay
            })
            .and_then(|assay| {
                assay.validate_structure()?;
                Ok(assay)
            });
        assert!(
            result.is_err(),
            "YAML_FILE_3 should be rejected (more than 2 levels)"
        );
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("nesting depth must be exactly 2 levels"),
            "Error message should mention the required nesting depth"
        );
    }

    #[test]
    fn test_assay_nesting_validation_2() {
        // Helper function to print region structure
        fn print_region_structure(region: &Region, indent: usize) {
            let indent_str = " ".repeat(indent);
            println!(
                "{}Region: {} (Type: {:?})",
                indent_str, region.region_id, region.region_type
            );
            for subregion in &region.subregions {
                print_region_structure(&subregion.read().unwrap(), indent + 2);
            }
        }

        println!("\nTesting YAML_FILE (expected valid):");
        let yaml_str = fs::read_to_string(YAML_FILE).expect("Failed to read file");
        let result = serde_yaml::from_str::<Assay>(&yaml_str)
            .context("Failed to parse valid YAML")
            .map(|assay| {
                println!("Structure for each modality in YAML_FILE:");
                for modality in &assay.modalities {
                    println!("\nModality: {:?}", modality);
                    if let Some(region) = assay.library_spec.get_modality(modality) {
                        print_region_structure(&region.read().unwrap(), 2);
                        let depth = region.read().unwrap().get_nesting_depth();
                        println!("Total nesting depth: {}", depth);
                    }
                }
                assay
            })
            .and_then(|assay| {
                assay.validate_structure()?;
                Ok(assay)
            });
        assert!(
            result.is_ok(),
            "YAML_FILE should have valid nesting depth (2 levels)"
        );

        println!("\nTesting YAML_FILE_3 (expected invalid):");
        let yaml_str3 = fs::read_to_string(YAML_FILE_3).expect("Failed to read file");
        let result = serde_yaml::from_str::<Assay>(&yaml_str3)
            .context("Failed to parse invalid YAML")
            .map(|assay| {
                println!("Structure for each modality in YAML_FILE_3:");
                for modality in &assay.modalities {
                    println!("\nModality: {:?}", modality);
                    if let Some(region) = assay.library_spec.get_modality(modality) {
                        print_region_structure(&region.read().unwrap(), 2);
                        let depth = region.read().unwrap().get_nesting_depth();
                        println!("Total nesting depth: {}", depth);
                    }
                }
                assay
            })
            .and_then(|assay| {
                assay.validate_structure()?;
                Ok(assay)
            });
        assert!(
            result.is_err(),
            "YAML_FILE_3 should be rejected (more than 2 levels)"
        );
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("nesting depth must be exactly 2 levels"),
            "Error message should mention the required nesting depth"
        );
    }
    #[test]
    fn test_case_insensitive_yaml_2() {
        // Test YAML with different cases
        let yaml = r#"
region_id: "test_region"
region_type: "BARCODE"  # uppercase
name: "Test Region"
sequence_type: "fixed"
sequence: "ACGT"
min_len: 4
max_len: 4
regions: []
"#;
        let region: Region = serde_yaml::from_str(yaml).expect("Failed to parse YAML");
        assert_eq!(region.region_type, RegionType::Barcode);

        // Test mixed case
        let yaml = r#"
region_id: "test_region"
region_type: "TruSeq_Read1"  # mixed case
name: "Test Region"
sequence_type: "fixed"
sequence: "ACGT"
min_len: 4
max_len: 4
regions: []
"#;
        let region: Region = serde_yaml::from_str(yaml).expect("Failed to parse YAML");
        assert_eq!(region.region_type, RegionType::TruseqRead1);
    }

    #[test]
    fn test_assay_type_detection() {
        // Test using scNanoATAC.yaml - should detect as LongRead
        let yaml_path = "../skills/precellar-usage/templates/scNanoATAC.yaml";

        // Check if the YAML file exists
        if !std::path::Path::new(yaml_path).exists() {
            println!(
                "Warning: {} not found, skipping assay type detection test",
                yaml_path
            );
            return;
        }

        match Assay::from_path(yaml_path) {
            Ok(assay) => {
                // scNanoATAC uses ATAC modality
                let modality = Modality::ATAC;

                // Check if FASTQ file exists before testing detection
                let mut segments = assay.get_segments_by_modality(modality);
                if let Some((read, _)) = segments.next() {
                    // Check if the FASTQ file path exists
                    if let Some(files) = &read.files {
                        if let Some(file_path) = files.first() {
                            if std::path::Path::new(&file_path.url).exists() {
                                println!("FASTQ file {} found", file_path.filename);
                                // Test assay type detection - should be LongRead for scNanoATAC
                                match assay.detect_assay_type(&modality) {
                                    Ok(assay_type) => {
                                        assert_eq!(
                                            assay_type,
                                            AssayType::LongRead,
                                            "scNanoATAC should be detected as LongRead assay type"
                                        );
                                        println!("Assay type detected: {:?}", assay_type);
                                    }
                                    Err(e) => {
                                        println!("Warning: Could not detect assay type: {}", e);
                                        println!("Error: {}", e);
                                    }
                                }
                            } else {
                                println!(
                                    "Warning: FASTQ file {} not found, testing YAML parsing only",
                                    file_path.filename
                                );
                            }
                        }
                    }
                } else {
                    println!("Warning: No segments found for ATAC modality");
                }
            }
            Err(e) => {
                panic!("Failed to parse scNanoATAC.yaml: {}", e);
            }
        }
    }

    #[test]
    fn test_duplicate_region_id_returns_err() {
        let yaml = r#"
!Assay
seqspec_version: 0.3.0
assay_id: dup
name: dup
doi: ""
date: "2025-01-01"
description: dup
modalities: [rna]
lib_struct: ""
library_protocol: Custom
library_kit: Custom
sequence_protocol: Illumina
sequence_kit: Custom
sequence_spec: []
library_spec:
- !Region
  region_id: rna
  region_type: rna
  name: RNA
  sequence_type: joined
  sequence: ""
  min_len: 0
  max_len: 0
  onlist: null
  regions:
  - !Region
    region_id: dup_id
    region_type: barcode
    name: BC1
    sequence_type: random
    sequence: NNNN
    min_len: 4
    max_len: 4
    onlist: null
    regions: null
  - !Region
    region_id: dup_id
    region_type: umi
    name: UMI
    sequence_type: random
    sequence: NNNN
    min_len: 4
    max_len: 4
    onlist: null
    regions: null
"#;
        let err = Assay::from_yaml_str(yaml).unwrap_err();
        assert!(format!("{err:#}").contains("Duplicate region id"));
    }

    #[test]
    fn test_validate_templates_and_errors() {
        let templates_dir = Path::new("../skills/precellar-usage/templates");
        if templates_dir.exists() {
            for entry in fs::read_dir(templates_dir).unwrap() {
                let path = entry.unwrap().path();
                if path.extension().and_then(|s| s.to_str()) == Some("yaml") {
                    let assay = Assay::from_path(&path)
                        .unwrap_or_else(|e| panic!("failed to load {:?}: {e:#}", path));
                    let report = assay.validate(false);
                    assert!(
                        report.is_valid(),
                        "template {:?} failed validation: {:?}",
                        path,
                        report.errors
                    );
                }
            }
        }

        // Long-read with <12 bp fixed anchor and missing whitelist should fail
        let bad_lr = r#"
!Assay
seqspec_version: 0.3.0
assay_id: bad_lr
name: bad_lr
doi: ""
date: "2025-01-01"
description: bad_lr
modalities: [atac]
lib_struct: ""
library_protocol: Custom
library_kit: Custom
sequence_protocol: ONT
sequence_kit: Custom
sequence_spec:
- !Read
  read_id: R1
  name: Read 1
  modality: atac
  primer_id: missing_primer
  min_len: 100
  max_len: 2147483647
  strand: unstranded
  files: null
library_spec:
- !Region
  region_id: atac
  region_type: atac
  name: ATAC
  sequence_type: joined
  sequence: ""
  min_len: 0
  max_len: 0
  onlist: null
  regions:
  - !Region
    region_id: p1
    region_type: custom_primer
    name: P1
    sequence_type: fixed
    sequence: ACGT
    min_len: 4
    max_len: 4
    onlist: null
    regions: null
  - !Region
    region_id: bc
    region_type: barcode
    name: BC
    sequence_type: onlist
    sequence: NNNNNNNN
    min_len: 8
    max_len: 8
    onlist: null
    regions: null
  - !Region
    region_id: gdna
    region_type: gdna
    name: gDNA
    sequence_type: random
    sequence: X
    min_len: 100
    max_len: 2147483647
    onlist: null
    regions: null
"#;
        let assay = Assay::from_yaml_str(bad_lr).unwrap();
        let report = assay.validate(false);
        assert!(!report.is_valid());
        assert!(report.errors.iter().any(|e| e.contains("missing_primer")));
        assert!(report.errors.iter().any(|e| e.contains("12 bp")));
        assert!(report.errors.iter().any(|e| e.contains("no onlist")));
    }

    #[test]
    fn test_update_region_and_add_long_reads() {
        let mut assay = Assay::from_path("../skills/precellar-usage/templates/10x_rna_v3.yaml").unwrap();
        assay
            .update_region(
                "rna-cell_barcode",
                None,
                None,
                None,
                None,
                None,
                Some("/tmp/custom_wl.txt"),
                Some(true),
            )
            .unwrap();
        let bc = assay
            .library_spec
            .get("rna-cell_barcode")
            .unwrap()
            .read()
            .unwrap();
        let onlist = bc.onlist.as_ref().unwrap();
        assert_eq!(onlist.url, "/tmp/custom_wl.txt");
        assert_eq!(onlist.urltype, UrlType::Local);
        assert!(onlist.rc);
        drop(bc);

        assay
            .add_long_reads(Modality::RNA, 150, None, None)
            .unwrap();
        let read = assay.sequence_spec.get("rna-R1").unwrap();
        assert_eq!(read.strand, Strand::Unstranded);
        assert_eq!(read.min_len, 150);
        assert_eq!(read.max_len, i32::MAX as u32);
        assert_eq!(read.primer_id, "rna-illumina_p5");
    }
}
