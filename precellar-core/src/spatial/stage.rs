use super::{CidMatch, SpatialLayout};
use crate::pipeline::{AnnotatedFastqBatch, FastqStage, MiddlewareQcReport};
use anyhow::{ensure, Result};
use rayon::prelude::*;
use serde_json::json;
use std::sync::Arc;

pub struct SpatialBarcodeStage {
    layout: Arc<SpatialLayout>,
    counts: [u64; 5],
}

impl SpatialBarcodeStage {
    pub fn new(layout: Arc<SpatialLayout>) -> Self {
        Self {
            layout,
            counts: [0; 5],
        }
    }
}

impl FastqStage for SpatialBarcodeStage {
    fn process(&mut self, batch: AnnotatedFastqBatch) -> Result<AnnotatedFastqBatch> {
        let classified: Vec<_> = crate::threads::run(|| {
            batch
                .into_par_iter()
                .map(|mut insert| {
                    let Some(bc) = insert.barcode.as_mut() else {
                        return (3, None);
                    };
                    if bc.raw.quality_scores().len() != 25 {
                        return (3, None);
                    }
                    match self.layout.locate(bc.raw.sequence()) {
                        CidMatch::Invalid => return (3, None),
                        CidMatch::Unmatched => return (1, None),
                        CidMatch::Ambiguous => return (2, None),
                        CidMatch::Position(..) => {}
                    }
                    let valid_umi = insert.umi.as_ref().is_some_and(|umi| {
                        umi.sequence().len() == 10
                            && umi.quality_scores().len() == 10
                            && umi.sequence().iter().all(|b| b"ACGT".contains(b))
                            && !umi.sequence().iter().all(|&b| b == b'A')
                            && umi.quality_scores().iter().all(|q| (33..=126).contains(q))
                            && umi.quality_scores().iter().filter(|&&q| q < 43).count() <= 1
                    });
                    if !valid_umi {
                        return (4, None);
                    }
                    bc.corrected = Some(bc.raw.sequence().to_vec());
                    (0, Some(insert))
                })
                .collect()
        });
        let mut accepted = Vec::new();
        for (class, insert) in classified {
            self.counts[class] += 1;
            if let Some(insert) = insert {
                accepted.push(insert);
            }
        }
        Ok(accepted)
    }

    fn finish(&mut self) -> Result<()> {
        ensure!(
            self.counts.iter().sum::<u64>() == 0 || self.counts[0] + self.counts[4] > 0,
            "no CID matches the chip mask; check mask, chemistry and CID orientation"
        );
        Ok(())
    }

    fn report(&self) -> Option<MiddlewareQcReport> {
        let [accepted, unmatched, ambiguous, invalid, invalid_umi] = self.counts;
        let exact = accepted + invalid_umi;
        let total = self.counts.iter().sum::<u64>();
        Some(MiddlewareQcReport {
            name: "spatial".into(),
            metrics: json!({
                "input_inserts": total, "exact_cid_inserts": exact,
                "unmatched_cid_inserts": unmatched, "ambiguous_cid_inserts": ambiguous,
                "invalid_cid_inserts": invalid, "invalid_umi_inserts": invalid_umi,
                "accepted_inserts": accepted,
                "frac_exact_cid": (total > 0).then(|| exact as f64 / total as f64),
                "profile": "stereo-seq-cid25-umi10-exact",
            }),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{AnnotatedFastq, Barcode};
    use noodles_fastq::Record;

    fn insert(cid: &[u8], umi: &[u8]) -> AnnotatedFastq {
        let record =
            |seq: &[u8]| Record::new(Default::default(), seq.to_vec(), vec![b'I'; seq.len()]);
        AnnotatedFastq {
            capture: None,
            barcode: Some(Barcode {
                raw: record(cid),
                corrected: None,
            }),
            umi: Some(record(umi)),
            read1: None,
            read2: Some(record(&[b'C'; 100])),
        }
    }

    #[test]
    fn spatial_fastq_filters_and_conserves_counts() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("mask.h5");
        super::super::stereo::tests::mask(
            &path,
            &[0, 0, 25, 500],
            (2, 3, 1),
            &[(0, 1, 1), (0, 2, 2), (1, 1, 2)],
        )?;
        let mut stage = SpatialBarcodeStage::new(Arc::new(SpatialLayout::stereo_seq(path, 50)?));
        let mut low = insert(b"CAAAAAAAAAAAAAAAAAAAAAAAA", b"CCCCCCCCCC");
        low.umi.as_mut().unwrap().quality_scores_mut()[0..2].copy_from_slice(b"!!");
        let output = stage.process(vec![
            insert(b"CAAAAAAAAAAAAAAAAAAAAAAAA", b"CCCCCCCCCC"),
            insert(b"GAAAAAAAAAAAAAAAAAAAAAAAA", b"CCCCCCCCCC"),
            insert(b"TAAAAAAAAAAAAAAAAAAAAAAAA", b"CCCCCCCCCC"),
            insert(b"NAAAAAAAAAAAAAAAAAAAAAAAA", b"CCCCCCCCCC"),
            insert(b"CAAAAAAAAAAAAAAAAAAAAAAAA", b"AAAAAAAAAA"),
            low,
        ])?;
        assert_eq!(output.len(), 1);
        assert_eq!(
            output[0].barcode.as_ref().unwrap().corrected.as_deref(),
            Some(b"CAAAAAAAAAAAAAAAAAAAAAAAA".as_slice())
        );
        let qc = stage.report().unwrap().metrics;
        for (key, expected) in [
            ("input_inserts", 6),
            ("exact_cid_inserts", 3),
            ("unmatched_cid_inserts", 1),
            ("ambiguous_cid_inserts", 1),
            ("invalid_cid_inserts", 1),
            ("invalid_umi_inserts", 2),
            ("accepted_inserts", 1),
        ] {
            assert_eq!(qc[key], expected, "{key}");
        }
        stage.finish()?;
        let mut missed = SpatialBarcodeStage::new(stage.layout.clone());
        assert!(missed
            .process(vec![insert(b"GAAAAAAAAAAAAAAAAAAAAAAAA", b"CCCCCCCCCC")])?
            .is_empty());
        assert!(missed.finish().is_err());
        let mut empty = SpatialBarcodeStage::new(stage.layout.clone());
        assert!(empty.process(Vec::new())?.is_empty());
        empty.finish()?;
        assert!(empty.report().unwrap().metrics["frac_exact_cid"].is_null());
        Ok(())
    }
}
