mod dedups;

use anyhow::Result;
use bed_utils::{
    bed::{BEDLike, ParseError, Strand},
    extsort::ExternalSorterBuilder,
};
use bitcode::{Decode, Encode};
use dedups::AlignmentInfo;
use itertools::Itertools;
use noodles_sam::{
    alignment::{record::Flags, Record},
    Header,
};
use rayon::prelude::ParallelSliceMut;
use std::{collections::BTreeMap, path::PathBuf};

use crate::{
    align::{MultiMap, MultiMapR, SNVs},
    fragment::dedups::{AlignmentMini, RemoveDuplicates},
};

pub type CellBarcode = String;

#[derive(Encode, Decode, Debug)]
pub struct ExtendedFields {
    pub first_segment: ReadInfo,
    pub second_segment: Option<ReadInfo>,
}

impl ExtendedFields {
    pub fn new(ali: &AlignmentInfo) -> Option<Self> {
        let first_segment = ReadInfo::new(&ali.read1)?;
        let second_segment = if let Some(ali2) = &ali.read2 {
            Some(ReadInfo::new(ali2)?)
        } else {
            None
        };
        Some(Self {
            first_segment,
            second_segment,
        })
    }

    pub fn add(&mut self, ali: &AlignmentInfo) {
        self.first_segment.update(&ali.read1);

        if let Some(read2) = ali.read2.as_ref() {
            self.second_segment.as_mut().unwrap().update(read2);
        }
    }
}

#[derive(Encode, Decode, Debug)]
pub struct ReadInfo {
    pub read_start: u32,
    pub read_end: u32,
    pub snps: Option<Vec<SNVs>>, // We use Option because most reads will not have SNPs
}

impl ReadInfo {
    pub(crate) fn new(ali: &AlignmentMini) -> Option<Self> {
        let snv = ali.snps.as_ref()?;
        let snps = if snv.is_empty() {
            None
        } else {
            Some(vec![snv.clone()])
        };
        Some(Self {
            read_start: ali.alignment_start - 1,
            read_end: ali.alignment_end,
            snps,
        })
    }

    fn len(&self) -> u32 {
        self.read_end - self.read_start
    }

    fn update(&mut self, ali: &AlignmentMini) {
        if ali.alignment_start - 1 < self.read_start {
            self.read_start = ali.alignment_start - 1;
        }
        if ali.alignment_end > self.read_end {
            self.read_end = ali.alignment_end;
        }

        if let Some(snp) = &ali.snps {
            if !snp.is_empty() {
                self.add_snp(snp.clone());
            }
        }
    }

    fn add_snp(&mut self, snp: SNVs) {
        if let Some(snps) = &mut self.snps {
            snps.push(snp);
        } else {
            self.snps = Some(vec![snp]);
        }
    }

    fn count_snp(&self) -> BTreeMap<String, u32> {
        let mut count = BTreeMap::new();
        if let Some(snps) = self.snps.as_ref() {
            snps.iter().for_each(|snp| {
                let key = snp
                    .to_string(self.read_start, self.read_start + self.len())
                    .unwrap();
                count.entry(key).and_modify(|e| *e += 1u32).or_insert(1);
            });
        }
        count
    }

    fn stringify(&self, n: u32) -> String {
        let mut count = self.count_snp();

        let n_snps = self.snps.as_ref().map(|x| x.len()).unwrap_or(0);
        let n_match = n - n_snps as u32;
        if n_match > 0 {
            count.insert(self.len().to_string(), n_match);
        }

        let snps = count
            .into_iter()
            .map(|(snv, c)| {
                if c == n {
                    snv
                } else {
                    format!("{}:{}", snv, c)
                }
            })
            .join(";");
        format!("{}\t{}", self.read_start, snps)
    }
}

/// Fragments from single-cell ATAC-seq experiment. Each fragment is represented
/// by a genomic coordinate, cell barcode and a integer value.
#[derive(Encode, Decode, Debug)]
pub struct Fragment {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub barcode: Option<CellBarcode>,
    pub count: u32,
    pub strand: Option<Strand>,
    pub extended: Option<ExtendedFields>,
}

impl Fragment {
    fn from_alignment(value: AlignmentInfo, shift_left: i64, shift_right: i64) -> Option<Fragment> {
        let extended = ExtendedFields::new(&value);
        if value.read2.is_none() {
            let start = (value.read1.alignment_start as u64).saturating_sub(1);
            let end = (value.read1.alignment_end as u64).min(value.reference_length);
            if end <= start {
                return None;
            }
            Some(Fragment {
                chrom: value.reference_sequence.clone(),
                start,
                end,
                barcode: Some(value.barcode.clone()),
                count: 1,
                strand: Some(if value.read1.is_reverse_complemented() {
                    Strand::Reverse
                } else {
                    Strand::Forward
                }),
                extended,
            })
        } else {
            let rec1_5p = value.read1.unclipped_5p() as i64;
            let rec2_5p = value.read2.as_ref().unwrap().unclipped_5p() as i64;
            let (raw_start, raw_end) = if rec1_5p < rec2_5p {
                (rec1_5p, rec2_5p)
            } else {
                (rec2_5p, rec1_5p)
            };
            let start = (raw_start - 1 + shift_left).max(0);
            let end = (raw_end + shift_right).min(value.reference_length as i64);
            if end <= start {
                return None;
            }

            Some(Fragment {
                chrom: value.reference_sequence.clone(),
                start: start as u64,
                end: end as u64,
                barcode: Some(value.barcode.clone()),
                count: 1,
                strand: None,
                extended,
            })
        }
    }
}

impl BEDLike for Fragment {
    fn chrom(&self) -> &str {
        &self.chrom
    }
    fn set_chrom(&mut self, chrom: &str) -> &mut Self {
        self.chrom = chrom.to_string();
        self
    }
    fn start(&self) -> u64 {
        self.start
    }
    fn set_start(&mut self, start: u64) -> &mut Self {
        self.start = start;
        self
    }
    fn end(&self) -> u64 {
        self.end
    }
    fn set_end(&mut self, end: u64) -> &mut Self {
        self.end = end;
        self
    }
    fn name(&self) -> Option<&str> {
        self.barcode.as_deref()
    }
    fn score(&self) -> Option<bed_utils::bed::Score> {
        Some(self.count.try_into().unwrap())
    }
    fn strand(&self) -> Option<Strand> {
        self.strand
    }
}

impl core::fmt::Display for Fragment {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(
            f,
            "{}\t{}\t{}\t{}\t{}",
            self.chrom(),
            self.start(),
            self.end(),
            self.barcode.as_deref().unwrap_or("."),
            self.count,
        )?;
        if let Some(strand) = self.strand() {
            write!(f, "\t{}", strand)?;
        } else {
            write!(f, "\t.")?;
        }
        if let Some(ext) = &self.extended {
            write!(f, "\t{}", ext.first_segment.stringify(self.count))?;
            if let Some(second_segment) = ext.second_segment.as_ref() {
                write!(f, "\t{}", second_segment.stringify(self.count))?;
            }
        }

        Ok(())
    }
}

impl std::str::FromStr for Fragment {
    type Err = ParseError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let mut fields = s.split('\t');
        let chrom = fields
            .next()
            .ok_or(ParseError::MissingReferenceSequenceName)?
            .to_string();
        let start = fields
            .next()
            .ok_or(ParseError::MissingStartPosition)
            .and_then(|s| lexical::parse(s).map_err(ParseError::InvalidStartPosition))?;
        let end = fields
            .next()
            .ok_or(ParseError::MissingEndPosition)
            .and_then(|s| lexical::parse(s).map_err(ParseError::InvalidEndPosition))?;
        let barcode = fields
            .next()
            .ok_or(ParseError::MissingName)
            .map(|s| match s {
                "." => None,
                _ => Some(s.into()),
            })?;
        let count = fields.next().map_or(Ok(1), |s| {
            if s == "." {
                Ok(1)
            } else {
                lexical::parse(s).map_err(ParseError::InvalidStartPosition)
            }
        })?;
        let strand = fields.next().map_or(Ok(None), |s| {
            if s == "." {
                Ok(None)
            } else {
                s.parse().map(Some).map_err(ParseError::InvalidStrand)
            }
        })?;
        Ok(Fragment {
            chrom,
            start,
            end,
            barcode,
            count,
            strand,
            extended: None, // FIXME: handle SNPs
        })
    }
}

#[derive(Debug, Clone)]
pub struct IntoFragOpts {
    pub shift_left: i64,  // Insertion site correction for the left end.
    pub shift_right: i64, // Insertion site correction for the right end.
    pub min_mapq: u8,
    pub chunk_size: usize,
    pub temp_dir: Option<PathBuf>,
    pub compute_snv: bool, // Whether to compute SNVs for fragments.
    pub use_aligned_5p_for_single_end: bool, // Use clipped alignment 5' end for single-end dedup (e.g. long reads).
    pub single_end_dedup_tolerance: u32, // Max 5' coordinate distance (bp) for single-end dedup clustering.
}

impl Default for IntoFragOpts {
    fn default() -> Self {
        Self {
            shift_left: 0,
            shift_right: 0,
            min_mapq: 30,
            chunk_size: 10000000,
            temp_dir: None,
            compute_snv: false,
            use_aligned_5p_for_single_end: false,
            single_end_dedup_tolerance: 0,
        }
    }
}

pub trait IntoFragments: Iterator {
    fn into_fragments<'a>(
        self,
        header: &'a Header,
        opts: IntoFragOpts,
    ) -> UniqueFragments<
        impl Iterator<Item = AlignmentInfo> + 'a,
        impl FnMut(&AlignmentInfo) -> String + 'a,
    >
    where
        Self: Iterator<Item = Vec<(Option<MultiMapR>, Option<MultiMapR>)>> + 'a + Sized,
    {
        let data = self.flat_map(move |chunk| {
            chunk.into_iter().flat_map(move |(r1, r2)| {
                if r1.is_some() && r2.is_some() {
                    let r1 = r1.unwrap();
                    let r2 = r2.unwrap();
                    if filter_read_pair((&r1.primary, &r2.primary), opts.min_mapq) {
                        AlignmentInfo::from_read_pair(
                            (&r1.primary, &r2.primary),
                            header,
                            opts.compute_snv,
                        )
                        .unwrap()
                    } else {
                        None
                    }
                } else {
                    let r = r1.or(r2).unwrap();
                    if filter_read(&r.primary, opts.min_mapq) {
                        AlignmentInfo::from_read(&r.primary, header, opts.compute_snv).unwrap()
                    } else {
                        None
                    }
                }
            })
        });

        let sorted = sort_by_barcode(data, opts.temp_dir.clone(), opts.chunk_size);
        UniqueFragments {
            shift_left: opts.shift_left,
            shift_right: opts.shift_right,
            use_aligned_5p_for_single_end: opts.use_aligned_5p_for_single_end,
            single_end_dedup_tolerance: opts.single_end_dedup_tolerance,
            chunks: sorted.chunk_by(|x| x.barcode.clone()),
        }
    }
}

impl<T, R> IntoFragments for T
where
    T: Iterator<Item = Vec<(Option<MultiMap<R>>, Option<MultiMap<R>>)>> + Sized,
    R: Record,
{
}

pub struct UniqueFragments<I: Iterator, F> {
    shift_left: i64,
    shift_right: i64,
    use_aligned_5p_for_single_end: bool,
    single_end_dedup_tolerance: u32,
    chunks: itertools::ChunkBy<String, I, F>,
}

impl<'a, I: Iterator<Item = AlignmentInfo>, F: FnMut(&AlignmentInfo) -> String> IntoIterator
    for &'a UniqueFragments<I, F>
{
    type Item = Vec<Fragment>;
    type IntoIter = UniqueFragmentsIter<'a, I, F>;

    fn into_iter(self) -> Self::IntoIter {
        UniqueFragmentsIter {
            shift_left: self.shift_left,
            shift_right: self.shift_right,
            use_aligned_5p_for_single_end: self.use_aligned_5p_for_single_end,
            single_end_dedup_tolerance: self.single_end_dedup_tolerance,
            iter: self.chunks.into_iter(),
        }
    }
}

pub struct UniqueFragmentsIter<'a, I: Iterator, F> {
    shift_left: i64,
    shift_right: i64,
    use_aligned_5p_for_single_end: bool,
    single_end_dedup_tolerance: u32,
    iter: itertools::structs::Groups<'a, String, I, F>,
}

impl<'a, I: Iterator<Item = AlignmentInfo>, F: FnMut(&AlignmentInfo) -> String> Iterator
    for UniqueFragmentsIter<'a, I, F>
{
    type Item = Vec<Fragment>;

    fn next(&mut self) -> Option<Self::Item> {
        let (_, chunk) = self.iter.next()?;
        let mut keyed: Vec<(bool, Fragment)> = chunk
            .into_iter()
            .remove_duplicates(
                self.shift_left,
                self.shift_right,
                self.use_aligned_5p_for_single_end,
                self.single_end_dedup_tolerance,
            )
            .drain()
            .map(|(fp, frag)| (fp.has_umi(), frag))
            .collect();
        crate::threads::run(|| {
            keyed.par_sort_unstable_by(|(umi_a, a), (umi_b, b)| {
                a.chrom()
                    .cmp(b.chrom())
                    .then_with(|| a.start().cmp(&b.start()))
                    .then_with(|| a.end().cmp(&b.end()))
                    .then_with(|| a.strand().cmp(&b.strand()))
                    .then_with(|| umi_a.cmp(umi_b))
                    .then_with(|| a.count.cmp(&b.count))
            })
        });
        let mut fragments: Vec<Fragment> = Vec::with_capacity(keyed.len());
        let mut prev_has_umi = false;
        for (has_umi, frag) in keyed {
            let can_merge = !has_umi
                && !prev_has_umi
                && frag.strand.is_none()
                && frag.extended.is_none()
                && fragments.last().is_some_and(|last| {
                    last.extended.is_none()
                        && last.chrom == frag.chrom
                        && last.start == frag.start
                        && last.end == frag.end
                        && last.strand == frag.strand
                });
            if can_merge {
                fragments.last_mut().unwrap().count += frag.count;
            } else {
                prev_has_umi = has_umi;
                fragments.push(frag);
            }
        }
        Some(fragments)
    }
}

fn sort_by_barcode<I, P>(
    reads: I,
    temp_dir: Option<P>,
    chunk_size: usize,
) -> impl ExactSizeIterator<Item = AlignmentInfo>
where
    I: Iterator<Item = AlignmentInfo>,
    P: AsRef<std::path::Path>,
{
    // The sorter sorts and writes chunks on its own pool; size it like the
    // shared pool instead of rayon's default of one thread per core.
    let mut sorter = ExternalSorterBuilder::new()
        .with_chunk_size(chunk_size)
        .with_compression(2)
        .num_threads(crate::threads::current_num_threads());
    if let Some(tmp) = temp_dir {
        sorter = sorter.with_tmp_dir(tmp);
    }
    sorter
        .build()
        .unwrap()
        .sort_by_async(reads, |a, b| a.barcode.cmp(&b.barcode))
        .unwrap()
        .map(|x| x.unwrap())
}

fn filter_read<R: Record>(record: &R, min_q: u8) -> bool {
    // flag (3852) meaning:
    //   - read unmapped
    //   - mate unmapped
    //   - not primary alignment
    //   - read fails platform/vendor quality checks
    //   - read is PCR or optical duplicate
    //   - supplementary alignment
    !record
        .flags()
        .unwrap()
        .intersects(Flags::from_bits_retain(3852))
        && record.mapping_quality().map_or(255, |x| x.unwrap().get()) >= min_q
}

fn filter_read_pair<R: Record>(pair: (&R, &R), min_q: u8) -> bool {
    filter_read(pair.0, min_q)
        && filter_read(pair.1, min_q)
        && pair.0.flags().unwrap().is_properly_segmented()
}

#[cfg(test)]
mod tests {
    use super::*;
    use bstr::BString;
    use noodles_sam::{
        self as sam,
        header::record::value::{map::ReferenceSequence, Map},
    };
    use std::num::NonZeroUsize;

    fn test_header() -> Header {
        let reference_sequences = [(
            BString::from("chr1"),
            Map::<ReferenceSequence>::new(NonZeroUsize::try_from(248956422).unwrap()),
        )]
        .into_iter()
        .collect();
        sam::Header::builder()
            .set_reference_sequences(reference_sequences)
            .build()
    }

    fn parse_record(header: &Header, sam_line: &str) -> sam::alignment::RecordBuf {
        let rec = sam::Record::try_from(sam_line.as_bytes()).unwrap();
        sam::alignment::RecordBuf::try_from_alignment_record(header, &rec).unwrap()
    }

    #[test]
    fn paired_fragment_uses_unclipped_5p_and_shifts() {
        let header = test_header();
        // Forward R1 with no 5' clip (pos=10069, 42M1I7M) and reverse R2 with 6S 5' clip (pos=10352, 14S29M6S).
        let r1 = parse_record(
            &header,
            "q1\t99\tchr1\t10069\t40\t42M1I7M\t=\t10352\t312\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let r2 = parse_record(
            &header,
            "q1\t147\tchr1\t10352\t40\t14S29M6S\t=\t10069\t-312\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let ali = AlignmentInfo::from_read_pair((&r1, &r2), &header, false)
            .unwrap()
            .unwrap();
        let frag = Fragment::from_alignment(ali, 4, -5).unwrap();
        assert_eq!(frag.start, 10072);
        assert_eq!(frag.end, 10381);
    }

    #[test]
    fn near_contig_start_soft_clip_does_not_underflow() {
        let header = test_header();
        // pos=2 with 3S 5' clip -> unclipped 1-based start = -1, 0-based = -2, +4 shift => 2.
        let r1 = parse_record(
            &header,
            "q2\t99\tchr1\t2\t40\t3S47M\t=\t100\t148\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let r2 = parse_record(
            &header,
            "q2\t147\tchr1\t100\t40\t50M\t=\t2\t-148\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let ali = AlignmentInfo::from_read_pair((&r1, &r2), &header, false)
            .unwrap()
            .unwrap();
        let frag = Fragment::from_alignment(ali, 4, -5).unwrap();
        assert_eq!(frag.start, 2);
        assert_eq!(frag.end, 144);
    }

    #[test]
    fn coalesces_duplicate_coordinates_across_orientations() {
        let header = test_header();
        // FR pair (100..200) and RF pair with identical unclipped 5p endpoints (100..200).
        let fr1 = parse_record(
            &header,
            "q3\t99\tchr1\t100\t40\t50M\t=\t151\t101\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let fr2 = parse_record(
            &header,
            "q3\t147\tchr1\t151\t40\t50M\t=\t100\t-101\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let rf1 = parse_record(
            &header,
            "q4\t83\tchr1\t51\t40\t50M\t=\t200\t-199\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let rf2 = parse_record(
            &header,
            "q4\t163\tchr1\t200\t40\t50M\t=\t51\t199\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let a1 = AlignmentInfo::from_read_pair((&fr1, &fr2), &header, false)
            .unwrap()
            .unwrap();
        let a2 = AlignmentInfo::from_read_pair((&rf1, &rf2), &header, false)
            .unwrap()
            .unwrap();
        let chunks = vec![a1, a2].into_iter().chunk_by(|x| x.barcode.clone());
        let unique = UniqueFragments {
            shift_left: 4,
            shift_right: -5,
            use_aligned_5p_for_single_end: false,
            single_end_dedup_tolerance: 0,
            chunks,
        };
        let mut out: Vec<Vec<Fragment>> = (&unique).into_iter().collect();
        assert_eq!(out.len(), 1);
        let frags = out.pop().unwrap();
        assert_eq!(frags.len(), 1);
        assert_eq!(frags[0].start, 103);
        assert_eq!(frags[0].end, 195);
        assert_eq!(frags[0].count, 2);
    }

    #[test]
    fn near_contig_end_soft_clip_is_clamped_to_reference_length() {
        let reference_sequences = [(
            BString::from("chr1"),
            Map::<ReferenceSequence>::new(NonZeroUsize::try_from(200).unwrap()),
        )]
        .into_iter()
        .collect();
        let header = sam::Header::builder()
            .set_reference_sequences(reference_sequences)
            .build();
        // Reverse R2 at pos=181 with 20M30S -> unclipped_end = 230, -5 shift = 225, clamped to 200.
        let r1 = parse_record(
            &header,
            "q5\t99\tchr1\t50\t40\t50M\t=\t181\t151\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let r2 = parse_record(
            &header,
            "q5\t147\tchr1\t181\t40\t20M30S\t=\t50\t-151\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\tFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\tCB:Z:ATCCTGCGTCTGGGAA",
        );
        let ali = AlignmentInfo::from_read_pair((&r1, &r2), &header, false)
            .unwrap()
            .unwrap();
        let frag = Fragment::from_alignment(ali, 4, -5).unwrap();
        assert_eq!(frag.start, 53);
        assert_eq!(frag.end, 200);
    }

    #[test]
    fn long_read_single_end_dedup_uses_aligned_5p_and_tolerance() {
        let header = test_header();
        // Three forward long-read alignments of the same UMI molecule:
        // - r1, r2 land at aligned start 1000 with different 5' soft-clip lengths (20S vs 45S)
        // - r3 lands at aligned start 1003 (within 5 bp tolerance) with 30S
        // - r4 lands at aligned start 1012 (outside 5 bp tolerance) -> distinct fragment
        // - r5 lands at aligned start 1000 with a different UMI -> distinct fragment
        let seq = "A".repeat(100);
        let qual = "F".repeat(100);
        let r1 = parse_record(
            &header,
            &format!("lr1\t0\tchr1\t1000\t60\t20S80M\t*\t0\t0\t{seq}\t{qual}\tCB:Z:ATCCTGCGTCTGGGAA\tRX:Z:ACGTACGT"),
        );
        let r2 = parse_record(
            &header,
            &format!("lr2\t0\tchr1\t1000\t60\t45S55M\t*\t0\t0\t{seq}\t{qual}\tCB:Z:ATCCTGCGTCTGGGAA\tRX:Z:ACGTACGT"),
        );
        let r3 = parse_record(
            &header,
            &format!("lr3\t0\tchr1\t1003\t60\t30S70M\t*\t0\t0\t{seq}\t{qual}\tCB:Z:ATCCTGCGTCTGGGAA\tRX:Z:ACGTACGT"),
        );
        let r4 = parse_record(
            &header,
            &format!("lr4\t0\tchr1\t1012\t60\t10S90M\t*\t0\t0\t{seq}\t{qual}\tCB:Z:ATCCTGCGTCTGGGAA\tRX:Z:ACGTACGT"),
        );
        let r5 = parse_record(
            &header,
            &format!("lr5\t0\tchr1\t1000\t60\t20S80M\t*\t0\t0\t{seq}\t{qual}\tCB:Z:ATCCTGCGTCTGGGAA\tRX:Z:TTTTTTTT"),
        );
        let alis: Vec<AlignmentInfo> = [&r1, &r2, &r3, &r4, &r5]
            .into_iter()
            .map(|r| AlignmentInfo::from_read(r, &header, false).unwrap().unwrap())
            .collect();
        let chunks = alis.into_iter().chunk_by(|x| x.barcode.clone());
        let unique = UniqueFragments {
            shift_left: 4,
            shift_right: -5,
            use_aligned_5p_for_single_end: true,
            single_end_dedup_tolerance: 5,
            chunks,
        };
        let mut out: Vec<Vec<Fragment>> = (&unique).into_iter().collect();
        assert_eq!(out.len(), 1);
        let frags = out.pop().unwrap();
        assert_eq!(frags.len(), 3);
        // Distinct UMI at 999 (count=1) and anchored cluster at 999 (count=3), plus distant read at 1011 (count=1).
        assert_eq!(frags[0].start, 999);
        assert_eq!(frags[0].count, 1);
        assert_eq!(frags[1].start, 999);
        assert_eq!(frags[1].count, 3);
        assert_eq!(frags[2].start, 1011);
        assert_eq!(frags[2].count, 1);
    }
}
