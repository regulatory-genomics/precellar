use super::config::Input;
use crate::align::{AnnotatedFastq, FastqExecution, FastqPlan};
use crate::qc::Metric;
use anyhow::{ensure, Context, Result};
use hic_tailor_core::{GenomicPayload, Molecule};
use noodles_fastq as fastq;
use std::{io::BufReader, path::Path, str::FromStr};

pub(super) struct Read {
    pub molecule: Molecule,
    pub raw_barcode: Option<Vec<u8>>,
    pub raw_barcode_quality: Option<Vec<u8>>,
}

pub(super) enum Source {
    Assay {
        execution: Box<FastqExecution>,
        sample: Option<String>,
        correct: bool,
    },
    Bulk {
        lanes: Vec<(std::path::PathBuf, Option<std::path::PathBuf>)>,
        lane: usize,
        readers: Option<(seqspec::FastqReader, Option<seqspec::FastqReader>)>,
        sample: Option<String>,
    },
}

impl Source {
    pub fn new(input: Input, batch: usize) -> Result<Self> {
        Ok(match input {
            Input::Seqspec {
                path,
                modality,
                sample,
                correct_barcodes,
            } => {
                let assay = seqspec::Assay::from_path(path)?;
                let execution =
                    FastqPlan::new(vec![assay], seqspec::Modality::from_str(&modality)?)
                        .build(correct_barcodes, batch)?;
                Self::Assay {
                    execution: Box::new(execution),
                    sample,
                    correct: correct_barcodes,
                }
            }
            Input::Fastq { r1, r2, sample } => Self::Bulk {
                lanes: r1
                    .into_iter()
                    .enumerate()
                    .map(|(i, r)| (r, r2.get(i).cloned()))
                    .collect(),
                lane: 0,
                readers: None,
                sample,
            },
        })
    }

    pub fn next(&mut self, batch_size: usize) -> Result<Option<Vec<Read>>> {
        match self {
            Self::Assay {
                execution,
                sample,
                correct,
            } => loop {
                let Some(batch) = execution.next_batch()? else {
                    return Ok(None);
                };
                let reads = batch
                    .into_iter()
                    .filter_map(|read| {
                        if *correct && read.barcode.as_ref().is_some_and(|b| b.corrected.is_none())
                        {
                            None
                        } else {
                            Some(from_annotated(read, sample.clone(), *correct))
                        }
                    })
                    .collect::<Result<Vec<_>>>()?;
                if !reads.is_empty() {
                    return Ok(Some(reads));
                }
            },
            Self::Bulk {
                lanes,
                lane,
                readers,
                sample,
            } => {
                let mut batch = Vec::with_capacity(batch_size);
                while batch.len() < batch_size {
                    if readers.is_none() {
                        let Some((r1, r2)) = lanes.get(*lane) else {
                            break;
                        };
                        *readers = Some((open(r1)?, r2.as_deref().map(open).transpose()?));
                    }
                    let (r1, r2) = readers.as_mut().unwrap();
                    let mut first = fastq::Record::default();
                    let n1 = r1.read_record(&mut first).context("reading first mate")?;
                    let mut second = fastq::Record::default();
                    let n2 = r2
                        .as_mut()
                        .map(|r| r.read_record(&mut second))
                        .transpose()
                        .context("reading second mate")?;
                    ensure!(
                        n2.is_none() || (n1 == 0) == (n2 == Some(0)),
                        "mate record counts differ"
                    );
                    if n1 == 0 {
                        *readers = None;
                        *lane += 1;
                        continue;
                    }
                    if n2.is_some() {
                        ensure!(
                            normalized_name(first.name()) == normalized_name(second.name()),
                            "mate read names differ"
                        );
                    }
                    validate_fastq(&first)?;
                    if n2.is_some() {
                        validate_fastq(&second)?;
                    }
                    let payload = match n2 {
                        None => GenomicPayload::SingleEnd {
                            seq: first.sequence().into(),
                            qual: first.quality_scores().into(),
                        },
                        Some(_) => GenomicPayload::PairedEnd {
                            r1_seq: first.sequence().into(),
                            r1_qual: first.quality_scores().into(),
                            r2_seq: second.sequence().into(),
                            r2_qual: second.quality_scores().into(),
                        },
                    };
                    batch.push(Read {
                        molecule: Molecule {
                            id: if n2.is_some() {
                                normalized_name(first.name())
                            } else {
                                first.name()
                            }
                            .into(),
                            payload,
                            cell_barcode: None,
                            cell_barcode_qual: None,
                            umi: None,
                            sample_id: sample.clone(),
                            hash: None,
                        },
                        raw_barcode: None,
                        raw_barcode_quality: None,
                    });
                }
                Ok((!batch.is_empty()).then_some(batch))
            }
        }
    }

    pub fn finish(self) -> Result<Option<serde_json::Value>> {
        match self {
            Self::Assay { execution, .. } => {
                let report = execution.finish()?;
                Ok(Some(report.fastq.to_json()))
            }
            Self::Bulk { .. } => Ok(None),
        }
    }
}

fn open(path: &Path) -> Result<seqspec::FastqReader> {
    // File::open shares seqspec's compression and input handling.
    let file = seqspec::File::from_fastq(path, false)?;
    Ok(seqspec::FastqReader::new(
        Box::new(BufReader::new(file.open()?)),
        0,
        0,
    ))
}

pub(super) fn fragment_map(
    path: &Path,
) -> Result<std::sync::Arc<dyn hic_tailor_core::FragmentLookup>> {
    use std::io::BufRead;
    let reader = BufReader::new(std::fs::File::open(path)?);
    let mut fragments = Vec::new();
    for (line_index, line) in reader.lines().enumerate() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<_> = line.split_whitespace().collect();
        ensure!(columns.len() >= 3, "invalid BED line {}", line_index + 1);
        let start: u64 = columns[1].parse().context("invalid BED start")?;
        let end: u64 = columns[2].parse().context("invalid BED end")?;
        ensure!(
            start < end,
            "invalid BED interval at line {}",
            line_index + 1
        );
        // The parser queries 1-based positions; BED intervals are 0-based.
        fragments.push(hic_tailor_core::RestrictionFragment {
            chr: columns[0].into(),
            start: start.checked_add(1).context("BED coordinate overflow")?,
            end: end.checked_add(1).context("BED coordinate overflow")?,
            frag_id: fragments.len() as u64,
        });
    }
    ensure!(!fragments.is_empty(), "fragment BED is empty");
    Ok(std::sync::Arc::new(
        hic_tailor_core::FragmentMap::from_fragments(fragments)?,
    ))
}

fn normalized_name(name: &[u8]) -> &[u8] {
    name.strip_suffix(b"/1")
        .or_else(|| name.strip_suffix(b"/2"))
        .unwrap_or(name)
}

fn validate_fastq(record: &fastq::Record) -> Result<()> {
    ensure!(!record.name().is_empty(), "empty read name");
    ensure!(
        record.sequence().len() == record.quality_scores().len(),
        "sequence/quality lengths differ"
    );
    ensure!(
        record
            .quality_scores()
            .iter()
            .all(|q| (33..=126).contains(q)),
        "invalid FASTQ quality"
    );
    ensure!(
        !record.name().iter().any(|b| b"\t\r\n".contains(b)),
        "read name contains a pairs delimiter"
    );
    Ok(())
}

fn from_annotated(read: AnnotatedFastq, sample: Option<String>, correct: bool) -> Result<Read> {
    let payload = match (&read.read1, &read.read2) {
        (Some(r1), Some(r2)) => {
            validate_fastq(r1)?;
            validate_fastq(r2)?;
            GenomicPayload::PairedEnd {
                r1_seq: r1.sequence().into(),
                r1_qual: r1.quality_scores().into(),
                r2_seq: r2.sequence().into(),
                r2_qual: r2.quality_scores().into(),
            }
        }
        (Some(r), None) | (None, Some(r)) => {
            validate_fastq(r)?;
            GenomicPayload::SingleEnd {
                seq: r.sequence().into(),
                qual: r.quality_scores().into(),
            }
        }
        _ => anyhow::bail!("annotated Hi-C molecule has no genomic read"),
    };
    let id = read
        .read1
        .as_ref()
        .or(read.read2.as_ref())
        .unwrap()
        .name()
        .into();
    let barcode = read.barcode.as_ref().and_then(|b| {
        if correct {
            b.corrected.clone()
        } else {
            Some(b.raw.sequence().to_vec())
        }
    });
    Ok(Read {
        raw_barcode: read.barcode.as_ref().map(|b| b.raw.sequence().to_vec()),
        raw_barcode_quality: read
            .barcode
            .as_ref()
            .map(|b| b.raw.quality_scores().to_vec()),
        molecule: Molecule {
            id,
            payload,
            cell_barcode: barcode,
            cell_barcode_qual: read
                .barcode
                .as_ref()
                .map(|b| b.raw.quality_scores().to_vec()),
            umi: read.umi.as_ref().map(|u| u.sequence().to_vec()),
            sample_id: sample,
            hash: None,
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::Barcode;
    fn fq(sequence: &[u8]) -> fastq::Record {
        fastq::Record::new(
            fastq::record::Definition::new("original/1", ""),
            sequence.to_vec(),
            vec![b'I'; sequence.len()],
        )
    }
    #[test]
    fn annotation_keeps_raw_corrected_cell_umi_and_sample() {
        let read = from_annotated(
            AnnotatedFastq {
                barcode: Some(Barcode {
                    raw: fq(b"ACGT"),
                    corrected: Some(b"TCGT".to_vec()),
                }),
                umi: Some(fq(b"GGGG")),
                read1: Some(fq(b"AACCGG")),
                read2: Some(fq(b"TTGGCC")),
            },
            Some("sample-A".into()),
            true,
        )
        .unwrap();
        assert_eq!(read.raw_barcode.as_deref(), Some(b"ACGT".as_slice()));
        assert_eq!(
            read.raw_barcode_quality.as_deref(),
            Some(b"IIII".as_slice())
        );
        assert_eq!(
            read.molecule.cell_barcode.as_deref(),
            Some(b"TCGT".as_slice())
        );
        assert_eq!(read.molecule.umi.as_deref(), Some(b"GGGG".as_slice()));
        assert_eq!(read.molecule.sample_id.as_deref(), Some("sample-A"));
        assert_eq!(read.molecule.id.as_slice(), b"original/1");
        assert!(read.molecule.is_paired_end());
    }
}
