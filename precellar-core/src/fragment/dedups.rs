// In Illumina sequencing, there are typically two types of duplicates:
// PCR duplicates and optical duplicates. Optical duplicates are sequences from
// one cluster in fact but identified by software from multiple adjacent clusters.
// They can be identified without alignment. You just check sequence and
// the coordinates on the image.
// PCR duplicates are usually identified after alignment.
// Dedup typically works by identifying read pairs having identical 5'-end
// coordinates (3'-end coordinates are not considered). The chance of
// two 5'-end coordinates being identical depends on the coverage, but usually small.
// You can calculate the theoretical false dedup rate using my formula
// (0.28*m/s/L, where m is the number of read pairs, s is the standard deviation
// of insert size distribution and L is the length of the genome;
// sharp insert size distribution (small s) increases false dedup rate unfortunately).
// If the empirical duplicate rate is much higher than this 0.28*m/s/L, they are true PCR duplicates.
// Dedup for single-end reads has high false positive rate given deep data.
// PCR duplicates do not necessarily have the same sequence OR the same length.
// The 5' end of the read is the most reliable position because
// if it's a PCR duplicate, it will be guaranteed to be the same at that end
// but not at the 3' end.

use anyhow::{Context, Result};
use bitcode::{Decode, Encode};
use itertools::Itertools;
use noodles_sam::alignment::record::Cigar;
use noodles_sam::alignment::record::{cigar::op::Kind, Flags};
use noodles_sam::alignment::RecordBuf;
use noodles_sam::Header;
use std::collections::{BTreeMap, HashMap};
use std::hash::Hash;

use crate::align::SNVs;
use crate::barcode::{get_barcode, get_umi};
use crate::fragment::Fragment;

// Library type    orientation   Vizualization according to first strand
// FF_firststrand  matching      3' <==2==----<==1== 5'
//                               5' ---------------- 3'
//
// FF_secondstrand matching      3' ---------------- 5'
//                               5' ==1==>----==2==> 3'
//
// RR_firststrand  matching      3' <==1==----<==2== 5'
//                               5' ---------------- 3'
//
// RR_secondstrand matching      3' ---------------- 5'
//                               5' ==2==>----==1==> 3'
//
// FR_firststrand  inward        3' ----------<==1== 5'
//                               5' ==2==>---------- 3'
//
// FR_secondstrand inward        3' ----------<==2== 5'
//                               5' ==1==>---------- 3'
//
// RF_firststrand  outward       3' <==2==---------- 5'
//                               5' ----------==1==> 3'
//
// RF_secondstrand outward       3' <==1==---------- 5'
//                               5' ----------==2==> 3'
#[derive(Eq, PartialEq, Debug, Hash, Clone, Copy)]
pub enum Orientation {
    F,
    R,
    FR,
    FF,
    RR,
    RF,
}

/// Reads are considered duplicates if and only if they have the same fingerprint.
#[derive(Eq, PartialEq, Debug, Hash)]
pub(crate) enum FingerPrint {
    Single {
        reference_id: u16,
        coord_5p: i32,
        orientation: Orientation,
        umi: Option<String>,
    },
    Paired {
        reference_id: u16,
        left_coord_5p: i32,
        right_coord_5p: i32,
        orientation: Orientation,
        umi: Option<String>,
    },
}

impl FingerPrint {
    pub(crate) fn has_umi(&self) -> bool {
        match self {
            FingerPrint::Single { umi, .. } | FingerPrint::Paired { umi, .. } => umi.is_some(),
        }
    }
}

/// Minimal information about an alignment extracted from the BAM record.
#[derive(Encode, Decode, Debug)]
pub(crate) struct AlignmentMini {
    pub alignment_start: u32, // 1-based start of the alignment
    pub alignment_end: u32,   // 1-based end of the alignment
    pub unclipped_start: i32, // 1-based start of the alignment without soft/hard clipping
    pub unclipped_end: i32,   // 1-based end of the alignment without soft/hard clipping
    pub flags: u16,
    pub snps: Option<SNVs>, // SNPs in the alignment
}

impl AlignmentMini {
    fn new(rec: &RecordBuf, compute_snv: bool) -> Result<Self> {
        let cigar = rec.cigar();
        let alignment_start: u32 = rec.alignment_start().unwrap().get().try_into()?;
        let alignment_end = rec.alignment_end().unwrap().get().try_into()?;
        let clip_groups = cigar.iter().map(Result::unwrap).chunk_by(|op| {
            let kind = op.kind();
            kind == Kind::HardClip || kind == Kind::SoftClip
        });
        let mut clips = clip_groups.into_iter();
        let clipped_start: u32 = clips.next().map_or(0, |(is_clip, x)| {
            if is_clip {
                x.map(|x| x.len() as u32).sum()
            } else {
                0
            }
        });
        let clipped_end: u32 = clips.last().map_or(0, |(is_clip, x)| {
            if is_clip {
                x.map(|x| x.len() as u32).sum()
            } else {
                0
            }
        });
        Ok(Self {
            alignment_start,
            alignment_end,
            unclipped_start: i32::try_from(alignment_start)? - i32::try_from(clipped_start)?,
            unclipped_end: i32::try_from(alignment_end)? + i32::try_from(clipped_end)?,
            flags: rec.flags().bits(),
            snps: if compute_snv {
                Some(SNVs::try_from(rec)?)
            } else {
                None
            },
        })
    }

    pub fn is_reverse_complemented(&self) -> bool {
        Flags::from_bits_retain(self.flags).is_reverse_complemented()
    }

    pub fn is_first_segment(&self) -> bool {
        Flags::from_bits_retain(self.flags).is_first_segment()
    }

    pub fn unclipped_5p(&self) -> i32 {
        if self.is_reverse_complemented() {
            self.unclipped_end
        } else {
            self.unclipped_start
        }
    }

    pub fn alignment_5p(&self) -> i32 {
        if self.is_reverse_complemented() {
            self.alignment_end as i32
        } else {
            self.alignment_start as i32
        }
    }
}

#[derive(Encode, Decode, Debug)]
pub struct AlignmentInfo {
    pub(crate) name: String,
    pub(crate) reference_sequence_id: u16,
    pub(crate) reference_sequence: String,
    pub(crate) reference_length: u64,
    pub(crate) read1: AlignmentMini,
    pub(crate) read2: Option<AlignmentMini>,
    pub(crate) barcode: String,
    pub(crate) umi: Option<String>,
}

impl AlignmentInfo {
    pub fn from_read(rec: &RecordBuf, header: &Header, compute_snv: bool) -> Result<Option<Self>> {
        let barcode = get_barcode(rec)?;
        if barcode.is_none() {
            return Ok(None);
        }

        let name = rec.name().unwrap().to_string();
        let reference_sequence_id: u16 = rec
            .reference_sequence_id()
            .context("no reference sequence id")?
            .try_into()?;
        let (ref_name, ref_seq) = header
            .reference_sequences()
            .get_index(reference_sequence_id as usize)
            .unwrap();
        let reference_sequence = ref_name.to_string();
        let reference_length = ref_seq.length().get() as u64;
        let umi = get_umi(rec)?;
        Ok(Some(Self {
            name,
            reference_sequence_id,
            reference_sequence,
            reference_length,
            read1: AlignmentMini::new(rec, compute_snv)?,
            read2: None,
            barcode: barcode.unwrap(),
            umi,
        }))
    }

    pub fn from_read_pair(
        records: (&RecordBuf, &RecordBuf),
        header: &Header,
        compute_snv: bool,
    ) -> Result<Option<Self>> {
        let rec1 = records.0;
        let rec2 = records.1;
        let barcode1 = get_barcode(rec1)?;
        let barcode2 = get_barcode(rec2)?;
        if barcode1 != barcode2 || barcode1.is_none() {
            return Ok(None);
        }

        let name1 = rec1.name().unwrap();
        let name2 = rec2.name().unwrap();
        assert!(name1 == name2, "Read names do not match");

        let reference_sequence_id1: u16 = rec1
            .reference_sequence_id()
            .context("no reference sequence id")?
            .try_into()?;
        let reference_sequence_id2: u16 = rec2
            .reference_sequence_id()
            .context("no reference sequence id")?
            .try_into()?;
        if reference_sequence_id1 != reference_sequence_id2 {
            return Ok(None);
        }
        let (ref_name, ref_seq) = header
            .reference_sequences()
            .get_index(reference_sequence_id1 as usize)
            .unwrap();
        Ok(Some(Self {
            name: name1.to_string(),
            reference_sequence_id: reference_sequence_id1,
            reference_sequence: ref_name.to_string(),
            reference_length: ref_seq.length().get() as u64,
            read1: AlignmentMini::new(rec1, compute_snv)?,
            read2: Some(AlignmentMini::new(rec2, compute_snv)?),
            barcode: barcode1.unwrap(),
            umi: get_umi(rec1)?,
        }))
    }
}

impl FingerPrint {
    pub(crate) fn from_alignment(ali: &AlignmentInfo, use_aligned_5p_for_single_end: bool) -> Self {
        if ali.read2.is_none() {
            let orientation = if ali.read1.is_reverse_complemented() {
                Orientation::R
            } else {
                Orientation::F
            };
            let coord_5p = if use_aligned_5p_for_single_end {
                ali.read1.alignment_5p()
            } else {
                ali.read1.unclipped_5p()
            };
            FingerPrint::Single {
                reference_id: ali.reference_sequence_id,
                coord_5p,
                orientation,
                umi: ali.umi.clone(),
            }
        } else {
            let this;
            let other;
            if ali.read1.unclipped_5p() < ali.read2.as_ref().unwrap().unclipped_5p() {
                this = &ali.read1;
                other = ali.read2.as_ref().unwrap();
            } else {
                other = &ali.read1;
                this = ali.read2.as_ref().unwrap();
            }

            let orientation = if this.is_reverse_complemented() == other.is_reverse_complemented() {
                if this.is_reverse_complemented() {
                    if this.is_first_segment() {
                        Orientation::RR
                    } else {
                        Orientation::FF
                    }
                } else if this.is_first_segment() {
                    Orientation::FF
                } else {
                    Orientation::RR
                }
            } else if this.is_reverse_complemented() {
                Orientation::RF
            } else {
                Orientation::FR
            };
            FingerPrint::Paired {
                reference_id: ali.reference_sequence_id,
                left_coord_5p: this.unclipped_5p(),
                right_coord_5p: other.unclipped_5p(),
                orientation,
                umi: ali.umi.clone(),
            }
        }
    }
}

pub trait RemoveDuplicates: Iterator {
    /// Removes PCR duplicates from a collection of `AlignmentInfo`.
    /// Returns a `HashMap` keyed by `FingerPrint` with deduplicated fragments.
    ///
    /// When `single_end_dedup_tolerance > 0`, single-end fragments sharing the
    /// same `(reference_id, orientation, umi)` whose 5' coordinates fall within
    /// `single_end_dedup_tolerance` bp of a higher-abundance anchor are merged
    /// into that anchor (unless `extended` SNV records are present).
    fn remove_duplicates(
        self,
        shift_left: i64,
        shift_right: i64,
        use_aligned_5p_for_single_end: bool,
        single_end_dedup_tolerance: u32,
    ) -> HashMap<FingerPrint, Fragment>
    where
        Self: Iterator<Item = AlignmentInfo> + Sized,
    {
        let mut result: HashMap<FingerPrint, Fragment> = HashMap::new();
        self.for_each(|ali| {
            let fingerprint = FingerPrint::from_alignment(&ali, use_aligned_5p_for_single_end);
            if let Some(existing) = result.get_mut(&fingerprint) {
                existing.count += 1;
                if let Some(snps) = existing.extended.as_mut() {
                    snps.add(&ali);
                }
            } else if let Some(fragment) = Fragment::from_alignment(ali, shift_left, shift_right) {
                result.insert(fingerprint, fragment);
            }
        });
        if single_end_dedup_tolerance == 0 {
            return result;
        }
        collapse_single_end_within_tolerance(result, single_end_dedup_tolerance)
    }
}

/// Abundance-anchored greedy clustering of single-end fragments within `tolerance` bp.
/// Prevents single-linkage chaining by only merging candidates directly into an anchor
/// whose 5' coordinate is within `tolerance` bp.
fn collapse_single_end_within_tolerance(
    input: HashMap<FingerPrint, Fragment>,
    tolerance: u32,
) -> HashMap<FingerPrint, Fragment> {
    type GroupKey = (u16, Orientation, Option<String>);
    let mut output: HashMap<FingerPrint, Fragment> = HashMap::with_capacity(input.len());
    let mut groups: HashMap<GroupKey, Vec<(i32, Fragment)>> = HashMap::new();

    for (fp, frag) in input {
        match fp {
            FingerPrint::Single {
                reference_id,
                coord_5p,
                orientation,
                umi,
            } if frag.extended.is_none() => {
                groups
                    .entry((reference_id, orientation, umi))
                    .or_default()
                    .push((coord_5p, frag));
            }
            other => {
                output.insert(other, frag);
            }
        }
    }

    let tol = tolerance as i64;
    for ((reference_id, orientation, umi), mut entries) in groups {
        // Highest support first; break ties deterministically by ascending 5' coordinate.
        entries.sort_unstable_by(|(coord_a, frag_a), (coord_b, frag_b)| {
            frag_b
                .count
                .cmp(&frag_a.count)
                .then_with(|| coord_a.cmp(coord_b))
        });

        let mut anchors: Vec<(i32, Fragment)> = Vec::new();
        let mut by_coord: BTreeMap<i32, usize> = BTreeMap::new();

        for (coord_5p, frag) in entries {
            let lo = (coord_5p as i64 - tol).clamp(i32::MIN as i64, i32::MAX as i64) as i32;
            let hi = (coord_5p as i64 + tol).clamp(i32::MIN as i64, i32::MAX as i64) as i32;
            let best_anchor = by_coord
                .range(lo..=hi)
                .min_by_key(|(&anchor_coord, &idx)| {
                    let dist = (coord_5p as i64 - anchor_coord as i64).abs();
                    (dist, std::cmp::Reverse(anchors[idx].1.count), anchor_coord)
                })
                .map(|(_, &idx)| idx);

            if let Some(idx) = best_anchor {
                anchors[idx].1.count += frag.count;
            } else {
                let idx = anchors.len();
                anchors.push((coord_5p, frag));
                by_coord.insert(coord_5p, idx);
            }
        }

        for (coord_5p, frag) in anchors {
            output.insert(
                FingerPrint::Single {
                    reference_id,
                    coord_5p,
                    orientation,
                    umi: umi.clone(),
                },
                frag,
            );
        }
    }

    output
}

impl<T> RemoveDuplicates for T where T: Iterator<Item = AlignmentInfo> + Sized {}

#[cfg(test)]
mod tests {
    use super::*;
    use bstr::BString;
    use noodles_sam::{
        self as sam,
        header::record::value::{map::ReferenceSequence, Map},
    };
    use std::num::NonZeroUsize;

    #[test]
    fn test_convert() -> Result<()> {
        let reference_sequences = [(
            BString::from("chr1"),
            Map::<ReferenceSequence>::new(NonZeroUsize::try_from(248956422)?),
        )]
        .into_iter()
        .collect();
        let header = sam::Header::builder()
            .set_reference_sequences(reference_sequences)
            .build();

        let sam = "1\t99\tchr1\t10003\t0\t4H50M2H\t=\t10083\t129\tCCCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAAC\tFFFF:FFFFF:FF:FF:FFFFFFFFFFFFFFFFF,FF:FF,FFFFFFFFF\tMD:Z:0A49";
        let rec = noodles_sam::Record::try_from(sam.as_bytes())?;
        let rec = noodles_sam::alignment::RecordBuf::try_from_alignment_record(&header, &rec)?;

        let ali = AlignmentMini::new(&rec, true)?;

        assert_eq!(ali.alignment_start, 10003);
        assert_eq!(ali.alignment_end, 10052);
        assert_eq!(ali.unclipped_start, 9999);
        assert_eq!(ali.unclipped_end, 10054);

        Ok(())
    }
}
