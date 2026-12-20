use crate::utils::rev_compl;
use anyhow::{bail, Result};
use indexmap::IndexMap;
use indicatif::{ProgressBar, ProgressDrawTarget, ProgressIterator, ProgressStyle};
use itertools::Itertools;
use log::{info, warn};
use noodles_sam::alignment::{
    record::data::field::{Tag, Value},
    Record,
};
use rand::distr::{slice::Choose, Distribution};
use rayon::prelude::*;
use seqspec::{Assay, FastqReader, Modality, Read, RegionId, SegmentInfo, SequenceType, UrlType};
use std::{
    collections::{HashMap, HashSet},
    io::BufReader,
    ops::{Deref, DerefMut},
};

const BC_MAX_QV: u8 = 66; // This is the illumina quality value
pub(crate) const BASE_OPTS: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// Options for barcode correction
#[derive(Debug)]
pub struct BarcodeCorrectOptions {
    /// threshold for sum of probability of error on barcode QVs. Barcodes exceeding
    /// this threshold will be marked as not valid.
    pub max_expected_errors: f64,
    /// if the posterior probability of a correction
    /// exceeds this threshold, the barcode will be corrected.
    pub bc_confidence_threshold: f64,
    /// The number of mismatches allowed in barcode
    pub max_mismatch: usize,
}

impl Default for BarcodeCorrectOptions {
    fn default() -> Self {
        Self {
            max_expected_errors: f64::MAX,
            bc_confidence_threshold: 0.975,
            max_mismatch: 1,
        }
    }
}

#[derive(Copy, Clone, Debug)]
pub enum BarcodeError {
    ExceedExpectedError(f64),
    LowConfidence(f64),
    NoMatch,
}

/// Count barcodes in a given assay and modality, returning a map of region IDs to their respective whitelists
#[derive(Debug)]
pub struct BarcodeAnalyzer {
    whitelists: IndexMap<RegionId, Whitelist>,
    /// Region IDs whose extracted barcode should be reverse-complemented before whitelist matching
    rc_regions: HashSet<String>,
    contains_umi: bool,
    num_reads: usize,
    pub barcode_correct_options: Option<BarcodeCorrectOptions>,
}

impl BarcodeAnalyzer {
    /// Spatial CID validity comes from the chip, not an observed-barcode census.
    pub(crate) fn passthrough(assay: &Assay, modality: Modality) -> Self {
        Self {
            whitelists: IndexMap::new(),
            rc_regions: HashSet::new(),
            contains_umi: assay
                .get_segments_by_modality(modality)
                .any(|(_, info)| info.iter().any(|x| x.is_umi())),
            num_reads: 0,
            barcode_correct_options: None,
        }
    }

    pub fn new(assay: &Assay, modality: Modality) -> Self {
        Self::new_with_options(assay, modality, true, None)
    }

    /// Build a [`BarcodeAnalyzer`] with optional barcode counting and record limit.
    ///
    /// When `count_barcodes` is false (e.g. barcode correction disabled), full-file
    /// FASTQ scanning is skipped while explicit whitelists and `rc_regions` are still
    /// loaded. When `max_reads` is `Some(limit)`, at most `limit` records per read
    /// are scanned for the census.
    pub(crate) fn new_with_options(
        assay: &Assay,
        modality: Modality,
        count_barcodes: bool,
        max_reads: Option<usize>,
    ) -> Self {
        // Determine if the assay contains UMI segments for the given modality
        let contains_umi = assay
            .get_segments_by_modality(modality)
            .any(|(_, info)| info.iter().any(|x| x.is_umi()));

        // Collect whitelists for barcode regions and identify RC regions
        let mut rc_regions = HashSet::new();
        let mut wl_builders: IndexMap<_, _> = assay
            .get_whitelists(modality)
            .into_iter()
            .map(|(k, v)| {
                let region = assay.library_spec.get(&k).unwrap().read().unwrap();
                if let Some(onlist) = &region.onlist {
                    if onlist.rc {
                        rc_regions.insert(k.clone());
                    }
                }
                if region.sequence_type == SequenceType::Onlist {
                    (k, WhitelistBuilder::new(v, true))
                } else {
                    warn!("Region '{}' contains barcodes but is not an onlist type. Barcode correction will not be performed.", k);
                    (k, WhitelistBuilder::new(v, false))
                }
            })
            .collect();

        if count_barcodes {
            // Keep reads that contain barcoded regions
            let barcoded_regions = assay
                .get_segments_by_modality(modality)
                .filter(|(_, info)| info.iter().any(|x| x.is_barcode()));

            barcoded_regions.for_each(|(read, segment_info)| {
                count_read_barcodes(read, &segment_info, &rc_regions, &mut wl_builders, max_reads)
                    .unwrap_or_else(|e| {
                        panic!("Failed to count barcodes in read '{}': {e:#}", read.read_id)
                    });
            });
        }

        let whitelists: IndexMap<_, _> = wl_builders
            .into_iter()
            .map(|(k, v)| (k, v.finish()))
            .collect();
        let num_reads = whitelists
            .values()
            .next()
            .map(|w| w.total_count)
            .unwrap_or(0);
        if count_barcodes {
            assert!(
                whitelists.values().map(|x| x.total_count).all_equal(),
                "All whitelists should have the same total read count"
            );
        }

        Self {
            whitelists,
            rc_regions,
            num_reads,
            contains_umi,
            barcode_correct_options: None,
        }
    }

    /// Check whether `seq` is an exact match in an explicit onlist whitelist
    /// for `region_id`. Returns `None` if `region_id` has no explicit onlist.
    pub(crate) fn contains_exact(&self, region_id: &str, seq: &[u8]) -> Option<bool> {
        let wl = self.whitelists.get(region_id)?;
        if !wl.has_explicit_onlist {
            return None;
        }
        Some(wl.barcode_counts.contains_key(seq))
    }

    pub fn num_reads(&self) -> usize {
        self.num_reads
    }

    /// Check if a barcode region requires reverse-complementing before whitelist matching
    pub fn should_rc(&self, region_id: &str) -> bool {
        self.rc_regions.contains(region_id)
    }

    pub fn summary(&self) {
        for (region_id, whitelist) in &self.whitelists {
            info!(
                "{:.2}% of sequences have an exact match in whitelist '{}'. Number of unique barcodes: {}.",
                whitelist.frac_exact_match() * 100.0,
                region_id,
                whitelist.num_seen_barcodes(),
            );
        }
    }

    /// Determine if a barcode is valid. A barcode is valid if any of the following conditions are met:
    /// 1) It is in the whitelist and the number of expected errors is less than the max_expected_errors.
    /// 2) It is not in the whitelist, but the number of expected errors is less than the max_expected_errors and the corrected barcode is in the whitelist.
    /// 3) If the whitelist does not exist, the barcode is always valid.
    ///
    /// Return the corrected barcode
    pub fn correct_barcode<'a>(
        &'a self,
        region_id: &str,
        barcode: &'a [u8],
        qual: &[u8],
    ) -> Result<&'a [u8], BarcodeError> {
        if let Some(options) = &self.barcode_correct_options {
            self.whitelists
                .get(region_id)
                .expect("barcode region not found in whitelist")
                .correct_barcode(barcode, qual, options)
        } else {
            Ok(barcode)
        }
    }
}

type BarcodeBuilders = IndexMap<RegionId, WhitelistBuilder>;

fn count_read_barcodes(
    read: &Read,
    segment_info: &SegmentInfo,
    rc_regions: &HashSet<String>,
    builders: &mut BarcodeBuilders,
    max_reads: Option<usize>,
) -> Result<()> {
    if max_reads == Some(0) {
        return Ok(());
    }
    let is_reverse = read.is_reverse();
    let count = |record: &noodles_fastq::Record, builders: &mut BarcodeBuilders| {
        if let Ok(segments) = segment_info.split(record) {
            for segment in segments.iter().filter(|segment| segment.is_barcode()) {
                let region_id = segment.region_id();
                let builder = builders.get_mut(region_id).unwrap_or_else(|| {
                    panic!("Region '{region_id}' not found in whitelist builders")
                });
                if is_reverse ^ rc_regions.contains(region_id) {
                    builder.add(&rev_compl(segment.seq));
                } else {
                    builder.add(segment.seq);
                }
            }
        }
    };

    let workers = crate::threads::current_num_threads();
    if let Some(files) = read.files.as_deref().filter(|files| {
        max_reads.is_none()
            && workers > 1
            && files.len() > 1
            && files.iter().all(|file| {
                file.urltype == UrlType::Local && file.filetype == "fastq" && !file.is_seqarc()
            })
    }) {
        info!(
            "Counting barcodes in read {} across {} FASTQ files ...",
            read.read_id,
            files.len()
        );
        // Each task scans a group of lanes into independent counters. Limit
        // the number of copies of the whitelist to the shared pool size.
        let seed = &*builders;
        let partials = crate::threads::run(|| {
            files
                .par_chunks(files.len().div_ceil(workers))
                .map(|lanes| -> Result<BarcodeBuilders> {
                    let mut partial = seed
                        .iter()
                        .map(|(id, builder)| (id.clone(), builder.empty_like()))
                        .collect();
                    let mut record = noodles_fastq::Record::default();
                    for lane in lanes {
                        let mut reader = FastqReader::new(
                            Box::new(BufReader::new(lane.open()?)),
                            read.min_len,
                            read.max_len,
                        )
                        .with_read_id(read.read_id.clone());
                        while reader.read_record(&mut record)? != 0 {
                            count(&record, &mut partial);
                        }
                    }
                    Ok(partial)
                })
                .collect::<Result<Vec<_>>>()
        })?;
        for partial in partials {
            for (id, counts) in partial {
                builders[&id].merge_counts(counts);
            }
        }
    } else {
        info!("Counting barcodes in read {} ...", read.read_id);
        let mut reader = read
            .try_open()?
            .ok_or_else(|| anyhow::anyhow!("No FASTQ input"))?;
        let spinner = ProgressBar::with_draw_target(None, ProgressDrawTarget::stderr_with_hz(1))
            .with_style(
                ProgressStyle::with_template(
                    "{spinner} Processed {human_pos} reads in {elapsed} ({per_sec}) ...",
                )
                .unwrap(),
            );
        let mut seen = 0usize;
        for record in reader.records().progress_with(spinner) {
            count(&record?, builders);
            seen += 1;
            if let Some(limit) = max_reads {
                if seen >= limit {
                    break;
                }
            }
        }
    }
    Ok(())
}

/// A map of oligo species to their frequency in a given library.
#[derive(Debug, Clone)]
struct OligoFrequncy(HashMap<Vec<u8>, usize>);

impl Deref for OligoFrequncy {
    type Target = HashMap<Vec<u8>, usize>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for OligoFrequncy {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl FromIterator<(Vec<u8>, usize)> for OligoFrequncy {
    fn from_iter<I: IntoIterator<Item = (Vec<u8>, usize)>>(iter: I) -> Self {
        Self(iter.into_iter().collect())
    }
}

// Implement default for OligoFrequncy
impl Default for OligoFrequncy {
    fn default() -> Self {
        Self::new()
    }
}

impl OligoFrequncy {
    pub fn new() -> Self {
        Self(HashMap::new())
    }

    /// The likelihood of a query oligo being generated by the library.
    /// If the query is present in the library, the likelihood is 1.0.
    /// Otherwise, the likelihood is calculated as
    pub fn likelihood<'a>(
        &'a self,
        query: &'a [u8],
        qual: &[u8],
        n_mismatch: usize,
    ) -> (&'a [u8], f64) {
        if n_mismatch == 0 {
            if self.0.contains_key(query) {
                (query, 1.0)
            } else {
                (query, 0.0)
            }
        } else if n_mismatch == 1 {
            self.likelihood1(query, qual)
        } else if n_mismatch == 2 {
            self.likelihood2(query, qual)
        } else {
            todo!()
        }
    }

    /// The likelihood up to 2 mismatches.
    fn likelihood2<'a>(&'a self, query: &'a [u8], qual: &[u8]) -> (&'a [u8], f64) {
        if self.0.contains_key(query) {
            return (query, 1.0);
        }

        let mut best_option = None;
        let mut total_likelihood = 0.0;
        let mut query_bytes = query.to_vec();

        // Single mismatch loop
        for (pos1, &qv1) in qual.iter().enumerate() {
            let qv1 = qv1.min(BC_MAX_QV);
            let original1 = query_bytes[pos1];

            for base1 in BASE_OPTS {
                if base1 != original1 {
                    query_bytes[pos1] = base1;

                    // Check for 1-mismatch barcode match
                    if let Some((key, raw_count)) = self.0.get_key_value(&query_bytes) {
                        let bc_count = 1 + raw_count;
                        let likelihood = bc_count as f64 * error_probability(qv1);
                        update_best_option(&mut best_option, likelihood, key);
                        total_likelihood += likelihood;
                    }

                    // Loop for the second mismatch
                    for (pos2, &qv2) in qual.iter().enumerate().skip(pos1 + 1) {
                        let qv2 = qv2.min(BC_MAX_QV);
                        let original2 = query_bytes[pos2];

                        for val2 in BASE_OPTS {
                            if val2 != original2 {
                                query_bytes[pos2] = val2;

                                // Check for 2-mismatch barcode match
                                if let Some((key, raw_count)) = self.0.get_key_value(&query_bytes) {
                                    let bc_count = 1 + raw_count;
                                    let likelihood = bc_count as f64
                                        * error_probability(qv1)
                                        * error_probability(qv2);
                                    update_best_option(&mut best_option, likelihood, key);
                                    total_likelihood += likelihood;
                                }
                            }
                        }
                        // Restore original value for second position
                        query_bytes[pos2] = original2;
                    }
                }
            }
            // Restore original value for first position
            query_bytes[pos1] = original1;
        }

        if let Some((best_like, best_bc)) = best_option {
            (best_bc, best_like / total_likelihood)
        } else {
            (query, 0.0)
        }
    }

    /// The likehood up to 1 mismatch.
    fn likelihood1<'a>(&'a self, query: &'a [u8], qual: &[u8]) -> (&'a [u8], f64) {
        if self.0.contains_key(query) {
            return (query, 1.0);
        }

        let mut best_option = None;
        let mut total_likelihood = 0.0;
        let mut query_bytes = query.to_vec();
        for (pos, &qv) in qual.iter().enumerate() {
            let qv = qv.min(BC_MAX_QV);
            let existing = query_bytes[pos];
            for val in BASE_OPTS {
                if val != existing {
                    query_bytes[pos] = val;
                    if let Some((key, raw_count)) = self.0.get_key_value(&query_bytes) {
                        let bc_count = 1 + raw_count;
                        let likelihood = bc_count as f64 * error_probability(qv);
                        update_best_option(&mut best_option, likelihood, key);
                        total_likelihood += likelihood;
                    }
                }
            }
            query_bytes[pos] = existing;
        }

        if let Some((best_like, best_bc)) = best_option {
            (best_bc, best_like / total_likelihood)
        } else {
            (query, 0.0)
        }
    }
}

// Helper function to update the best option
fn update_best_option<'a>(
    best_option: &mut Option<(f64, &'a [u8])>,
    likelihood: f64,
    key: &'a [u8],
) {
    match best_option {
        None => *best_option = Some((likelihood, key)),
        Some(ref old_best) => {
            if old_best.0 < likelihood {
                *best_option = Some((likelihood, key));
            }
        }
    }
}

/// A whitelist manager that handles barcode validation, counting, and prediction.
#[derive(Debug, Clone)]
pub(crate) struct Whitelist {
    barcode_counts: OligoFrequncy,
    mismatch_count: usize,
    pub(crate) total_count: usize,
    pub(crate) has_explicit_onlist: bool,
}

impl Whitelist {
    pub(crate) fn builder<I, S>(valid_barcodes: I) -> WhitelistBuilder
    where
        I: IntoIterator<Item = S>,
        S: Into<Vec<u8>>,
    {
        // Floating barcodes use the same on-list semantics as cell barcodes.
        // The caller must provide a non-empty explicit whitelist.
        WhitelistBuilder::new(valid_barcodes, true)
    }

    pub(crate) fn correct_barcode<'a>(
        &'a self,
        barcode: &'a [u8],
        qual: &[u8],
        options: &BarcodeCorrectOptions,
    ) -> Result<&'a [u8], BarcodeError> {
        let expected_errors: f64 = qual.iter().map(|&q| error_probability(q)).sum();
        if expected_errors >= options.max_expected_errors {
            return Err(BarcodeError::ExceedExpectedError(expected_errors));
        }

        let (corrected, probability) =
            self.barcode_counts
                .likelihood(barcode, qual, options.max_mismatch);
        if probability <= 0.0 {
            Err(BarcodeError::NoMatch)
        } else if probability >= options.bc_confidence_threshold {
            Ok(corrected)
        } else {
            Err(BarcodeError::LowConfidence(probability))
        }
    }

    pub fn num_seen_barcodes(&self) -> usize {
        self.barcode_counts.values().filter(|&&x| x > 0).count()
    }

    pub fn frac_exact_match(&self) -> f64 {
        if self.total_count == 0 {
            0.0
        } else {
            1.0 - (self.mismatch_count as f64 / self.total_count as f64)
        }
    }
}

pub(crate) struct WhitelistBuilder {
    whitelist_exists: bool,
    barcode_counts: OligoFrequncy,
    mismatch_count: usize,
    total_count: usize,
    call_cell_enabled: bool,
}

impl WhitelistBuilder {
    // Preserve the supplied whitelist and settings, but not observed counts.
    fn empty_like(&self) -> Self {
        Self::new(
            self.barcode_counts
                .keys()
                .filter(|_| self.whitelist_exists)
                .cloned(),
            self.call_cell_enabled,
        )
    }

    // Merge a counter created by `empty_like` before any cell calling.
    fn merge_counts(&mut self, other: Self) {
        for (barcode, count) in other.barcode_counts.0 {
            if count != 0 {
                *self.barcode_counts.entry(barcode).or_insert(0) += count;
            }
        }
        self.mismatch_count += other.mismatch_count;
        self.total_count += other.total_count;
    }

    /// Create a new whitelist builder from list of valid barcodes.
    /// This list can be empty, in which case the whitelist will be predicted from the observed barcodes.
    pub(crate) fn new<I: IntoIterator<Item = S>, S: Into<Vec<u8>>>(
        valid_barcodes: I,
        call_cell_enabled: bool,
    ) -> Self {
        let barcode_counts: OligoFrequncy =
            valid_barcodes.into_iter().map(|x| (x.into(), 0)).collect();
        let whitelist_exists = !barcode_counts.is_empty();
        Self {
            whitelist_exists,
            barcode_counts,
            mismatch_count: 0,
            total_count: 0,
            call_cell_enabled,
        }
    }

    /// Add a barcode to the whitelist builder.
    pub(crate) fn add(&mut self, barcode: &[u8]) {
        if self.whitelist_exists {
            // If a whitelist exists, only count barcodes in the whitelist
            if let Some(count) = self.barcode_counts.get_mut(barcode) {
                *count += 1;
            } else {
                self.mismatch_count += 1;
            }
        } else if barcode.len() > 1 && barcode.iter().all(|x| BASE_OPTS.contains(x)) {
            // Whitelist does not exist, count all valid barcodes
            *self.barcode_counts.entry(barcode.to_vec()).or_insert(0) += 1;
        } else {
            self.mismatch_count += 1;
        }

        self.total_count += 1;
    }

    /// Finalize the whitelist builder and return the whitelist.
    /// If a whitelist was provided or cell_calling is false, the provided whitelist will be used.
    /// Otherwise, cell calling will be performed to predict the whitelist.
    pub(crate) fn finish(mut self) -> Whitelist {
        if self.whitelist_exists
            || !self.call_cell_enabled
            || !self.barcode_counts.values().any(|&c| c > 0)
        {
            Whitelist {
                barcode_counts: self.barcode_counts,
                mismatch_count: self.mismatch_count,
                total_count: self.total_count,
                has_explicit_onlist: self.whitelist_exists && self.call_cell_enabled,
            }
        } else {
            let threshold = compute_cell_filter_threshold(self.barcode_counts.iter().map(|x| *x.1));
            let barcode_counts = self
                .barcode_counts
                .0
                .into_iter()
                .filter(|x| {
                    if x.1 >= threshold {
                        true
                    } else {
                        self.mismatch_count += x.1;
                        false
                    }
                })
                .collect();
            Whitelist {
                barcode_counts,
                mismatch_count: self.mismatch_count,
                total_count: self.total_count,
                has_explicit_onlist: false,
            }
        }
    }
}

/// Convert Illumina quality scores to base-calling error probabilities, i.e.,
/// the probability of an incorrect base call.
#[inline(always)]
fn error_probability(qual: u8) -> f64 {
    let offset = 33.0; // Illumina quality score offset
    10f64.powf(-((qual as f64 - offset) / 10.0))
}

/// Gets the cell barcode from a BAM record.
pub fn get_barcode<R: Record>(record: &R) -> Result<Option<String>> {
    if let Some(data_result) = record.data().get(&Tag::CELL_BARCODE_ID) {
        if let Ok(Value::String(bc)) = data_result {
            match std::str::from_utf8(bc) {
                Ok(s) => {
                    return Ok(Some(s.to_string()));
                }
                Err(e) => {
                    bail!("Failed to parse cell barcode as UTF-8: {}", e)
                }
            }
        }
    }
    Ok(None)
}

pub(crate) fn get_umi<R: Record>(rec: &R) -> Result<Option<String>> {
    Ok(rec
        .data()
        .get(&Tag::UMI_SEQUENCE)
        .transpose()?
        .and_then(|x| match x {
            Value::String(umi) => Some(umi.to_string()),
            _ => None,
        }))
}

/// Compute the knee point from a descending sorted list of counts.
/// The order of the counts is assumed to be descending and is not checked.
/// The knee point is the point on the curve where the second derivative is maximized.
fn get_knee_point(sorted_counts: &[usize]) -> usize {
    // Find the point of maximum curvature on log-log scale
    let mut max_curvature = 0.0;
    let mut knee_idx = 0;

    for i in 1..(sorted_counts.len().min(10000) - 1) {
        if sorted_counts[i] == 0 {
            break;
        }

        let prev = ((i - 1) as f64 + 1.0).ln();
        let curr = ((i) as f64 + 1.0).ln();
        let next = ((i + 1) as f64 + 1.0).ln();

        let prev_val = (sorted_counts[i - 1] as f64).ln();
        let curr_val = (sorted_counts[i] as f64).ln();
        let next_val = (sorted_counts[i + 1] as f64).ln();

        // Approximate second derivative at point i
        let curvature =
            ((next_val - curr_val) / (next - curr)) - ((curr_val - prev_val) / (curr - prev));

        if curvature.abs() > max_curvature {
            max_curvature = curvature.abs();
            knee_idx = i;
        }
    }

    knee_idx
}

/// Get the range of values to use for empty drops background by chemistry type
fn get_empty_drops_range(
    chemistry_description: Option<&str>,
    num_probe_bcs: Option<usize>,
) -> (usize, usize) {
    let n_partitions = match chemistry_description {
        Some("v3LT") => 9000,
        Some("v4") => {
            if let Some(probe_bcs) = num_probe_bcs {
                if probe_bcs > 1 {
                    80000 * probe_bcs
                } else {
                    160000
                }
            } else {
                160000
            }
        }
        _ => {
            if let Some(probe_bcs) = num_probe_bcs {
                if probe_bcs > 1 {
                    45000 * probe_bcs
                } else {
                    90000
                }
            } else {
                90000
            }
        }
    };

    (n_partitions / 2, n_partitions)
}

/// Use the OrdMag algorithm to compute the threshold for the whitelist prediction,
/// where UMI counts are above the threshold are considered as cells (i.e., belongs to the whitelist).
fn compute_cell_filter_threshold(counts: impl IntoIterator<Item = usize>) -> usize {
    let nonzero_counts: Vec<_> = counts.into_iter().filter(|x| *x > 0).sorted().collect();
    let n = nonzero_counts.len();
    let quantile = 0.99;
    let num_bootstrap_samples = 1000;
    let distr = Choose::new(&nonzero_counts).unwrap();

    let num_recovered = (0..num_bootstrap_samples)
        .map(|_| {
            let sample: Vec<_> = distr
                .sample_iter(&mut rand::rng())
                .take(n)
                .copied()
                .sorted()
                .collect();
            estimate_recovered_cells_ordmag(&sample)
        })
        .sum::<usize>() as f64
        / num_bootstrap_samples as f64;

    let baseline_idx = (num_recovered * (1.0 - quantile)).round() as usize;
    let baseline_idx = baseline_idx.min(n.saturating_sub(1));

    let top_n = (0..num_bootstrap_samples)
        .map(|_| {
            let sample: Vec<_> = distr
                .sample_iter(&mut rand::rng())
                .take(n)
                .copied()
                .sorted()
                .collect();
            find_within_ordmag(&sample, baseline_idx)
        })
        .sum::<usize>() as f64
        / num_bootstrap_samples as f64;
    let top_n = top_n.round() as usize;

    nonzero_counts[n - top_n - 1]
}

/// Estimate the number of recovered cells using order-of-magnitude approach.
// The OrdMag algorithm estimates the initial number of recovered cells by calling
// barcodes as cells if their total UMI counts exceed m/10, where m is the 99th
// percentile of the top N barcodes based on total UMI counts. The estimation
// process involves finding a value x that approximates OrdMag(x) by minimizing a
// loss function: (OrgMag(x) - x)^2 / x.
fn estimate_recovered_cells_ordmag(sorted_counts: &[usize]) -> usize {
    let quantile = 0.99;
    let n = sorted_counts.len();

    let mut max = 18;
    let mut num_recoverd = 1;
    std::iter::from_fn(|| {
        max -= 1;
        if max >= 0 {
            let baseline_idx = (num_recoverd as f64 * (1.0 - quantile)).round() as usize;
            let baseline_idx = baseline_idx.min(n.saturating_sub(1));
            let num_obs = find_within_ordmag(sorted_counts, baseline_idx);
            let loss = compute_loss(num_obs, num_recoverd);
            let result = (num_recoverd, loss);
            num_recoverd <<= 1;
            Some(result)
        } else {
            None
        }
    })
    .min_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
    .unwrap()
    .0
}

fn find_within_ordmag(sorted_counts: &[usize], baseline_idx: usize) -> usize {
    let n = sorted_counts.len();
    let baseline = sorted_counts[n - baseline_idx - 1];
    let cutoff = ((0.1 * baseline as f64).round() as usize).max(1);
    n - sorted_counts.binary_search(&cutoff).unwrap_or_else(|x| x)
}

fn compute_loss(num_obs: usize, num_exp: usize) -> f64 {
    (num_obs - num_exp).pow(2) as f64 / num_exp as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parallel_fastq_counts_match_serial_scan() -> Result<()> {
        use seqspec::{File, Region, RegionType, Strand};
        use std::io::Write;

        let dir = tempfile::tempdir()?;
        let mut files = Vec::new();
        for (lane, sequences) in [["AACCAGTC", "AACCNNNN"], ["TTTTAGTC", "CCCCACTG"]]
            .into_iter()
            .enumerate()
        {
            let path = dir.path().join(format!("lane{lane}.fastq.gz"));
            let mut writer = seqspec::utils::create_file(
                &path,
                Some(seqspec::utils::Compression::Gzip),
                None,
                1,
            )?;
            for (i, seq) in sequences.into_iter().enumerate() {
                // The trailing base is clipped by the read's maximum length.
                writeln!(writer, "@read{lane}_{i}\n{seq}A\n+\nIIIIIIIII")?;
            }
            drop(writer);
            files.push(File::from_fastq(&path, false)?);
        }
        let read = Read {
            min_len: 8,
            max_len: 8,
            strand: Strand::Neg,
            files: Some(files),
            ..Read::default()
        };
        let segment_info = SegmentInfo::new(
            [
                ("listed", SequenceType::Onlist),
                ("observed", SequenceType::Random),
            ]
            .map(|(id, sequence_type)| Region {
                region_id: id.into(),
                region_type: RegionType::Barcode,
                name: id.into(),
                sequence_type,
                sequence: "NNNN".into(),
                min_len: 4,
                max_len: 4,
                onlist: None,
                subregions: Vec::new(),
            }),
            true,
        );
        let rc_regions = HashSet::from([String::from("listed")]);
        let scan = |workers| -> Result<BarcodeBuilders> {
            let mut builders = IndexMap::from([
                (
                    "listed".into(),
                    WhitelistBuilder::new(
                        [b"AACC".to_vec(), b"CCCC".to_vec(), b"AAAA".to_vec()],
                        true,
                    ),
                ),
                (
                    "observed".into(),
                    WhitelistBuilder::new(Vec::<Vec<u8>>::new(), false),
                ),
            ]);
            for (id, seq) in [("listed", b"CCCC"), ("observed", b"GACT")] {
                builders[id].add(seq);
            }
            crate::threads::with_threads(workers, || {
                count_read_barcodes(&read, &segment_info, &rc_regions, &mut builders, None)
            })??;
            Ok(builders)
        };

        let serial = scan(1)?;
        let parallel = scan(2)?;
        for (id, want) in &serial {
            let got = &parallel[id];
            assert_eq!(got.barcode_counts.0, want.barcode_counts.0);
            assert_eq!(got.total_count, 5);
            assert_eq!(got.total_count, want.total_count);
            assert_eq!(got.mismatch_count, 1);
            assert_eq!(got.mismatch_count, want.mismatch_count);
        }
        assert_eq!(parallel["listed"].barcode_counts[b"AACC".as_slice()], 2);
        assert_eq!(parallel["listed"].barcode_counts[b"AAAA".as_slice()], 0);
        assert_eq!(parallel["observed"].barcode_counts[b"GACT".as_slice()], 3);
        Ok(())
    }

    #[test]
    fn test_find_within_ordmag() {
        let counts = &[50, 60, 70, 80, 90, 100, 700, 800, 900, 1000];

        // With baseline_idx 0 (using max value as baseline)
        // baseline = 1000, cutoff = 100
        assert_eq!(find_within_ordmag(counts, 0), 5);

        // With baseline_idx 1 (using second highest value as baseline)
        // baseline = 900, cutoff = 90
        assert_eq!(find_within_ordmag(counts, 1), 6);
    }
}
