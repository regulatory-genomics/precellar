use anyhow::{bail, Result};
use futures::StreamExt;
use noodles_fastq as fastq;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use seqspec::utils::{open_file_async, rev_compl, Compression};
use std::collections::{HashMap, HashSet};
use std::str::FromStr;
use tokio::runtime::Runtime;

const ASSAY_LENGTH_THRESHOLD: f64 = 500.0;

/// Built-in primer/adapter sequences (5'->3' forward orientation) scanned by `inspect_fastq`.
const KNOWN_ADAPTERS: &[(&str, &[u8])] = &[
    ("illumina_p5", b"AATGATACGGCGACCACCGAGATCTACAC"),
    ("illumina_p7", b"ATCTCGTATGCCGTCTTCTGCTTG"),
    ("truseq_read1", b"TCTTTCCCTACACGACGCTCTTCCGATCT"),
    ("truseq_read2", b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
    ("nextera_read1", b"TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"),
    ("nextera_read2", b"CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"),
    ("me1", b"AGATGTGTATAAGAGACAG"),
    ("me2", b"CTGTCTCTTATACACATCT"),
    ("tso_10x", b"TGTACTCTGCGTTGATACCACTGCTT"),
    ("adapter_10x", b"CTACACGACGCTCTTCCGATCT"),
    ("flt_prefix", b"ACTAAAGGCCATTACGGC"),
];

/// Myers bit-vector semi-global edit distance for patterns with `1 <= len <= 64`.
/// Returns `(min_edit_distance, best_end_inclusive)`.
fn myers_search(pattern: &[u8], text: &[u8]) -> Option<(usize, usize)> {
    let m = pattern.len();
    if m == 0 || m > 64 || text.is_empty() {
        return None;
    }
    let mut peq = [0u64; 256];
    for (i, &b) in pattern.iter().enumerate() {
        let up = b.to_ascii_uppercase();
        peq[up as usize] |= 1u64 << i;
        peq[up.to_ascii_lowercase() as usize] |= 1u64 << i;
    }

    let mut pv = !0u64;
    let mut mv = 0u64;
    let mut score = m as i32;
    let mask = 1u64 << (m - 1);
    let mut best_score = score;
    let mut best_end = 0usize;

    for (j, &c) in text.iter().enumerate() {
        let eq = peq[c as usize];
        let xv = eq | mv;
        let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
        let mut ph = mv | !(xh | pv);
        let mut mh = pv & xh;
        if (ph & mask) != 0 {
            score += 1;
        } else if (mh & mask) != 0 {
            score -= 1;
        }
        ph <<= 1;
        mh <<= 1;
        pv = mh | !(xv | ph);
        mv = ph & xv;
        if score < best_score {
            best_score = score;
            best_end = j;
        }
    }
    Some((best_score.max(0) as usize, best_end))
}

fn median_usize(values: &mut [usize]) -> usize {
    if values.is_empty() {
        return 0;
    }
    values.sort_unstable();
    values[values.len() / 2]
}

fn percentile_usize(sorted: &[usize], p: f64) -> usize {
    if sorted.is_empty() {
        return 0;
    }
    let idx = (((sorted.len() - 1) as f64) * p).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

fn has_homopolymer_run(seq: &[u8], target: u8, min_len: usize) -> bool {
    let mut run = 0usize;
    for &b in seq {
        if b.to_ascii_uppercase() == target {
            run += 1;
            if run >= min_len {
                return true;
            }
        } else {
            run = 0;
        }
    }
    false
}

fn is_low_complexity_kmer(kmer: &[u8]) -> bool {
    let mut counts = [0usize; 4];
    for &b in kmer {
        match b {
            b'A' => counts[0] += 1,
            b'C' => counts[1] += 1,
            b'G' => counts[2] += 1,
            b'T' => counts[3] += 1,
            _ => return true,
        }
    }
    let max_c = *counts.iter().max().unwrap_or(&0);
    max_c * 4 >= kmer.len() * 3
}

struct AdapterHitSummary {
    name: &'static str,
    end: &'static str,
    strand: &'static str,
    frac_reads: f64,
    median_offset: usize,
}

fn scan_adapters(
    windows: &[&[u8]],
    end_label: &'static str,
    from_right: bool,
    max_error_rate: f64,
) -> Vec<AdapterHitSummary> {
    let n = windows.len();
    if n == 0 {
        return Vec::new();
    }
    let mut hits = Vec::new();
    for &(name, pat_fwd) in KNOWN_ADAPTERS {
        let pat_rc = rev_compl(pat_fwd);
        let max_edits = ((pat_fwd.len() as f64) * max_error_rate).floor() as usize;
        for (strand_label, pat) in [("fwd", pat_fwd), ("rc", pat_rc.as_slice())] {
            let mut offsets = Vec::new();
            for &win in windows {
                if let Some((dist, end_pos)) = myers_search(pat, win) {
                    if dist <= max_edits {
                        let offset = if from_right {
                            win.len().saturating_sub(end_pos + 1)
                        } else {
                            (end_pos + 1).saturating_sub(pat.len())
                        };
                        offsets.push(offset);
                    }
                }
            }
            let frac = offsets.len() as f64 / n as f64;
            if frac >= 0.05 {
                let med = median_usize(&mut offsets);
                hits.push(AdapterHitSummary {
                    name,
                    end: end_label,
                    strand: strand_label,
                    frac_reads: frac,
                    median_offset: med,
                });
            }
        }
    }
    hits.sort_by(|a, b| {
        b.frac_reads
            .partial_cmp(&a.frac_reads)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    hits
}

struct KmerSummary {
    kmer: String,
    frac_reads: f64,
    median_offset: usize,
}

fn find_enriched_kmers(
    windows: &[&[u8]],
    k: usize,
    from_right: bool,
    top_n: usize,
) -> Vec<KmerSummary> {
    let n = windows.len();
    if n == 0 || k == 0 {
        return Vec::new();
    }
    let mut kmer_offsets: HashMap<Vec<u8>, Vec<usize>> = HashMap::new();
    let mut seen: HashSet<Vec<u8>> = HashSet::new();

    for &win in windows {
        if win.len() < k {
            continue;
        }
        seen.clear();
        let upper: Vec<u8> = win.iter().map(|b| b.to_ascii_uppercase()).collect();
        for pos in 0..=(upper.len() - k) {
            let slice = &upper[pos..pos + k];
            if is_low_complexity_kmer(slice) {
                continue;
            }
            if seen.insert(slice.to_vec()) {
                let offset = if from_right {
                    upper.len() - (pos + k)
                } else {
                    pos
                };
                kmer_offsets.entry(slice.to_vec()).or_default().push(offset);
            }
        }
    }

    let min_count = ((n as f64) * 0.10).ceil() as usize;
    let mut out: Vec<KmerSummary> = kmer_offsets
        .into_iter()
        .filter(|(_, offs)| offs.len() >= min_count.max(2))
        .map(|(kmer, mut offs)| {
            let frac = offs.len() as f64 / n as f64;
            let med = median_usize(&mut offs);
            KmerSummary {
                kmer: String::from_utf8_lossy(&kmer).into_owned(),
                frac_reads: frac,
                median_offset: med,
            }
        })
        .collect();

    out.sort_by(|a, b| {
        b.frac_reads
            .partial_cmp(&a.frac_reads)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.kmer.cmp(&b.kmer))
    });
    out.truncate(top_n);
    out
}

/// Inspect a sample of reads from a FASTQ file to help infer library structure.
///
/// Automatically selects `"short-read"` or `"long-read"` analysis using the
/// 500 bp average-length threshold (matching `Assay.detect_assay_type`), unless
/// overridden via `mode`.
///
/// Parameters
/// ----------
/// in_fq : Path | str
///     Local path or URL to a FASTQ file (plain, gzip, or zstd).
/// max_reads : int, optional
///     Maximum number of records to sample (default: 2000).
/// mode : str, optional
///     Analysis mode: `"auto"` (default), `"short-read"`, or `"long-read"`.
/// end_window : int, optional
///     Length of the 5' and 3' end windows inspected in long-read mode (default: 250).
/// consensus_threshold : float, optional
///     Minimum dominant-base fraction for non-N consensus calls in short-read mode (default: 0.8).
/// kmer_size : int, optional
///     K-mer length for enriched end-kmer discovery in long-read mode (default: 12).
/// input_compression : Literal['gzip', 'zst'] | None, optional
///     Explicit compression format when reading from a URL.
///
/// Returns
/// -------
/// dict
///     Structured summary containing read length statistics, sample reads, and
///     mode-specific structural clues (per-position consensus & fixed runs for
///     short-read; 5'/3' adapter hits, enriched k-mers, and poly-A/T rates for
///     long-read).
#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(
    signature = (
        in_fq,
        *,
        max_reads=2000,
        mode="auto",
        end_window=250,
        consensus_threshold=0.8,
        kmer_size=12,
        input_compression=None,
    ),
    text_signature = "(in_fq, *, max_reads=2000, mode='auto', end_window=250, consensus_threshold=0.8, kmer_size=12, input_compression=None)",
)]
pub fn inspect_fastq<'py>(
    py: Python<'py>,
    in_fq: Bound<'py, PyAny>,
    max_reads: usize,
    mode: &str,
    end_window: usize,
    consensus_threshold: f64,
    kmer_size: usize,
    input_compression: Option<&str>,
) -> Result<Bound<'py, PyDict>> {
    if max_reads == 0 {
        bail!("max_reads must be greater than zero");
    }
    if !(0.5..=1.0).contains(&consensus_threshold) {
        bail!("consensus_threshold must be between 0.5 and 1.0");
    }
    if !matches!(mode, "auto" | "short-read" | "long-read") {
        bail!("Invalid mode '{}'. Expected 'auto', 'short-read', or 'long-read'", mode);
    }

    let in_fq_str: String = if let Ok(s) = in_fq.extract::<String>() {
        s
    } else {
        let p: std::path::PathBuf = in_fq.extract()?;
        p.to_string_lossy().into_owned()
    };

    let input_compression = input_compression
        .map(Compression::from_str)
        .transpose()
        .map_err(anyhow::Error::msg)?;

    let sequences: Vec<Vec<u8>> = Runtime::new()?.block_on(async {
        let reader = open_file_async(&in_fq_str, input_compression).await?;
        let mut reader = fastq::r#async::io::Reader::new(tokio::io::BufReader::new(reader));
        let mut records = reader.records();
        let mut seqs = Vec::with_capacity(max_reads.min(4096));
        while let Some(record) = records.next().await {
            let record = record?;
            seqs.push(record.sequence().to_vec());
            if seqs.len() >= max_reads {
                break;
            }
        }
        anyhow::Ok(seqs)
    })?;

    if sequences.is_empty() {
        bail!("FASTQ file contains no records: {}", in_fq_str);
    }

    let n = sequences.len();
    let mut lengths: Vec<usize> = sequences.iter().map(|s| s.len()).collect();
    lengths.sort_unstable();
    let sum_len: usize = lengths.iter().sum();
    let mean_len = sum_len as f64 / n as f64;
    let resolved_mode = match mode {
        "short-read" => "short-read",
        "long-read" => "long-read",
        _ => {
            if mean_len >= ASSAY_LENGTH_THRESHOLD {
                "long-read"
            } else {
                "short-read"
            }
        }
    };

    let result = PyDict::new(py);
    result.set_item("mode", resolved_mode)?;
    result.set_item("num_reads", n)?;

    let len_dict = PyDict::new(py);
    len_dict.set_item("min", lengths[0])?;
    len_dict.set_item("median", percentile_usize(&lengths, 0.5))?;
    len_dict.set_item("p90", percentile_usize(&lengths, 0.9))?;
    len_dict.set_item("max", *lengths.last().unwrap())?;
    len_dict.set_item("mean", (mean_len * 10.0).round() / 10.0)?;
    result.set_item("length", len_dict)?;

    // Sample reads preview (up to 5 reads)
    let samples: Vec<String> = sequences
        .iter()
        .take(5)
        .map(|s| {
            if resolved_mode == "long-read" && s.len() > 240 {
                format!(
                    "{}...{}",
                    String::from_utf8_lossy(&s[..120]),
                    String::from_utf8_lossy(&s[s.len() - 120..])
                )
            } else {
                String::from_utf8_lossy(s).into_owned()
            }
        })
        .collect();
    result.set_item("sample_reads", samples)?;

    if resolved_mode == "short-read" {
        let max_pos = (*lengths.last().unwrap()).min(250);
        let mut counts = vec![[0usize; 5]; max_pos]; // A, C, G, T, other
        let mut totals = vec![0usize; max_pos];
        for seq in &sequences {
            for (i, &b) in seq.iter().take(max_pos).enumerate() {
                totals[i] += 1;
                let idx = match b.to_ascii_uppercase() {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => 4,
                };
                counts[i][idx] += 1;
            }
        }
        let bases = [b'A', b'C', b'G', b'T'];
        let mut consensus = Vec::with_capacity(max_pos);
        for i in 0..max_pos {
            let tot = totals[i];
            if tot == 0 || tot * 2 < n {
                consensus.push(b'N');
                continue;
            }
            let (best_idx, &best_cnt) = counts[i][..4]
                .iter()
                .enumerate()
                .max_by_key(|&(_, c)| c)
                .unwrap();
            if (best_cnt as f64) / (tot as f64) >= consensus_threshold {
                consensus.push(bases[best_idx]);
            } else {
                consensus.push(b'N');
            }
        }
        let consensus_str = String::from_utf8_lossy(&consensus).into_owned();
        result.set_item("consensus", &consensus_str)?;

        // Extract contiguous fixed runs >= 4 bp
        let fixed_runs = PyList::empty(py);
        let mut start = None;
        for (i, &b) in consensus.iter().enumerate() {
            if b != b'N' {
                if start.is_none() {
                    start = Some(i);
                }
            } else if let Some(s) = start.take() {
                if i - s >= 4 {
                    let d = PyDict::new(py);
                    d.set_item("start", s)?;
                    d.set_item("end", i)?;
                    d.set_item("sequence", &consensus_str[s..i])?;
                    fixed_runs.append(d)?;
                }
            }
        }
        if let Some(s) = start {
            if consensus.len() - s >= 4 {
                let d = PyDict::new(py);
                d.set_item("start", s)?;
                d.set_item("end", consensus.len())?;
                d.set_item("sequence", &consensus_str[s..])?;
                fixed_runs.append(d)?;
            }
        }
        result.set_item("fixed_runs", fixed_runs)?;

        let windows: Vec<&[u8]> = sequences.iter().map(|s| s.as_slice()).collect();
        let hits = scan_adapters(&windows, "read", false, 0.08);
        let hit_list = PyList::empty(py);
        for h in hits {
            let d = PyDict::new(py);
            d.set_item("name", h.name)?;
            d.set_item("strand", h.strand)?;
            d.set_item("frac_reads", (h.frac_reads * 1000.0).round() / 1000.0)?;
            d.set_item("median_offset", h.median_offset)?;
            hit_list.append(d)?;
        }
        result.set_item("adapter_hits", hit_list)?;
    } else {
        // Long-read mode: inspect 5' and 3' end windows
        let w = end_window.max(50);
        let win_5p: Vec<&[u8]> = sequences
            .iter()
            .map(|s| &s[..s.len().min(w)])
            .collect();
        let win_3p: Vec<&[u8]> = sequences
            .iter()
            .map(|s| &s[s.len().saturating_sub(w)..])
            .collect();

        let mut all_hits = scan_adapters(&win_5p, "5p", false, 0.15);
        all_hits.extend(scan_adapters(&win_3p, "3p", true, 0.15));
        all_hits.sort_by(|a, b| {
            b.frac_reads
                .partial_cmp(&a.frac_reads)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let hit_list = PyList::empty(py);
        for h in all_hits {
            let d = PyDict::new(py);
            d.set_item("name", h.name)?;
            d.set_item("end", h.end)?;
            d.set_item("strand", h.strand)?;
            d.set_item("frac_reads", (h.frac_reads * 1000.0).round() / 1000.0)?;
            d.set_item("median_offset", h.median_offset)?;
            hit_list.append(d)?;
        }
        result.set_item("adapter_hits", hit_list)?;

        let kmers_dict = PyDict::new(py);
        for (label, wins, from_right) in [("5p", &win_5p, false), ("3p", &win_3p, true)] {
            let list = PyList::empty(py);
            for km in find_enriched_kmers(wins, kmer_size, from_right, 5) {
                let d = PyDict::new(py);
                d.set_item("kmer", km.kmer)?;
                d.set_item("frac_reads", (km.frac_reads * 1000.0).round() / 1000.0)?;
                d.set_item("median_offset", km.median_offset)?;
                list.append(d)?;
            }
            kmers_dict.set_item(label, list)?;
        }
        result.set_item("enriched_kmers", kmers_dict)?;

        let poly = PyDict::new(py);
        let rate = |wins: &[&[u8]], base: u8| -> f64 {
            let c = wins
                .iter()
                .filter(|s| has_homopolymer_run(s, base, 10))
                .count();
            ((c as f64 / n as f64) * 1000.0).round() / 1000.0
        };
        poly.set_item("5p_poly_t", rate(&win_5p, b'T'))?;
        poly.set_item("5p_poly_a", rate(&win_5p, b'A'))?;
        poly.set_item("3p_poly_t", rate(&win_3p, b'T'))?;
        poly.set_item("3p_poly_a", rate(&win_3p, b'A'))?;
        result.set_item("poly_tail", poly)?;
    }

    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_myers_search_exact_and_indel() {
        let pat = b"TCTTTCCCTACACGACGCTCTTCCGATCT";
        let text = b"GGGGGTCTTTCCCTACACGACGCTCTTCCGATCTAAAA";
        let (dist, end_pos) = myers_search(pat, text).unwrap();
        assert_eq!(dist, 0);
        assert_eq!(end_pos + 1 - pat.len(), 5);

        // 1 deletion inside pattern
        let text_del = b"GGGGGTCTTTCCCTACACGAGCTCTTCCGATCTAAAA";
        let (dist2, _) = myers_search(pat, text_del).unwrap();
        assert_eq!(dist2, 1);
    }

    #[test]
    fn test_find_enriched_kmers_detects_custom_linker() {
        let mut reads = Vec::new();
        for i in 0..20 {
            let prefix = format!("ACGT{}", if i % 2 == 0 { "GCTA" } else { "TGAC" });
            let suffix = format!(
                "{}{}",
                if i % 2 == 0 { "AACC" } else { "TTGG" },
                if i % 3 == 0 { "GCTA" } else { "CAGT" }
            );
            let seq = format!("{}CGATCGATCGAT{}", prefix, suffix);
            reads.push(seq.into_bytes());
        }
        let slices: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();
        let top = find_enriched_kmers(&slices, 12, false, 3);
        assert!(!top.is_empty());
        assert_eq!(top[0].kmer, "CGATCGATCGAT");
        assert!((top[0].frac_reads - 1.0).abs() < 1e-6);
        assert_eq!(top[0].median_offset, 8);
    }
}
