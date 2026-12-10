use super::{config::Options, input::Read, sort::Contact};
use crate::align::Minimap2Aligner;
use anyhow::Result;
use hic_tailor_core::{
    self as core, AlignmentRecord, AlignmentResult, Config, Digester, DigestionResult, Fragment,
    FragmentOrigin, InternedStrings, ParseMode, ParseOptions, ReadMate, Statistics,
};
use noodles_fastq::{record::Definition, Record};
use noodles_sam::alignment::record::cigar::op::Kind;
use std::{collections::HashMap, sync::Arc};

pub(super) struct Processed {
    pub fragments: usize,
    pub contacts: Vec<Contact>,
}

pub(super) fn process(
    read: &Read,
    aligner: &mut Minimap2Aligner,
    opts: &Options,
    digester: Option<&Digester>,
    parse_config: &Config,
    interned: &InternedStrings,
) -> Result<Processed> {
    let molecule = &read.molecule;
    let result = if molecule.is_single_end() {
        core::digest_single_end(molecule, digester, opts.min_frag_len)
    } else if opts.stitch {
        #[cfg(feature = "hic-stitch")]
        {
            match core::stitch_pair(molecule, &core::StitchParams::default()) {
                core::StitchResult::Stitched(merged) => {
                    core::digest_stitched(&merged, digester, opts.min_frag_len, opts.cut)
                }
                core::StitchResult::Unstitched(pair, _) => {
                    core::digest_unstitched(&pair, digester, opts.min_frag_len, opts.cut)
                }
            }
        }
        #[cfg(not(feature = "hic-stitch"))]
        anyhow::bail!("stitch backend unavailable")
    } else {
        core::digest_unstitched(molecule, digester, opts.min_frag_len, opts.cut)
    };
    let fragments: Vec<Fragment> = match result {
        DigestionResult::Cut(a, b) | DigestionResult::Pair(a, b, _) => vec![a, b],
        DigestionResult::Stitched(f) => vec![f],
        DigestionResult::Multi(f) => f,
        DigestionResult::Discard | DigestionResult::Uncut => vec![],
    };
    let count = fragments.len();
    if count == 0 {
        return Ok(Processed {
            fragments: 0,
            contacts: vec![],
        });
    }
    let mut alignments = Vec::new();
    for (index, fragment) in fragments.iter().enumerate() {
        let record = Record::new(
            Definition::new(format!("fragment-{index}"), ""),
            fragment.seq.to_vec(),
            fragment.qual.to_vec(),
        );
        for alignment in aligner.align_read(&record)? {
            let flags = alignment.flags();
            let chr = alignment
                .reference_sequence_id()
                .and_then(|i| {
                    aligner
                        .get_header()
                        .reference_sequences()
                        .get_index(i)
                        .map(|(name, _)| Arc::<str>::from(name.to_string()))
                })
                .unwrap_or_else(|| Arc::from("!"));
            let mut cigar = String::new();
            for op in alignment.cigar().as_ref() {
                let symbol = match op.kind() {
                    Kind::Match => 'M',
                    Kind::Insertion => 'I',
                    Kind::Deletion => 'D',
                    Kind::Skip => 'N',
                    Kind::SoftClip => 'S',
                    Kind::HardClip => 'H',
                    Kind::Pad => 'P',
                    Kind::SequenceMatch => '=',
                    Kind::SequenceMismatch => 'X',
                };
                use std::fmt::Write;
                write!(&mut cigar, "{}{symbol}", op.len())?;
            }
            let mate = match fragment.origin {
                FragmentOrigin::R1 | FragmentOrigin::StitchedLeft => ReadMate::R1,
                FragmentOrigin::R2 | FragmentOrigin::StitchedRight => ReadMate::R2,
                FragmentOrigin::StitchedNoCut => ReadMate::Unknown,
            };
            let mut result = AlignmentResult::new(
                molecule.id.clone(),
                mate,
                AlignmentRecord {
                    chr,
                    pos: alignment.alignment_start().map(usize::from).unwrap_or(0),
                    strand: if flags.is_reverse_complemented() {
                        '-'
                    } else {
                        '+'
                    },
                    mapq: alignment.mapping_quality().map(u8::from).unwrap_or(0),
                    is_mapped: !flags.is_unmapped(),
                    cigar: if cigar.is_empty() {
                        "*".into()
                    } else {
                        cigar.into()
                    },
                    seq_start: 0,
                    seq_end: fragment.seq.len(),
                },
            );
            result.is_secondary = flags.is_secondary();
            result.is_supplementary = flags.is_supplementary();
            alignments.push(result);
        }
    }
    let mode = match opts.parse_mode.as_str() {
        "walk-sequential" => ParseMode::WalkSequential,
        "walk-overlap" => ParseMode::WalkOverlap,
        "walk-expand" => ParseMode::WalkExpand,
        _ => ParseMode::Legacy,
    };
    let options = ParseOptions {
        mode,
        min_mapq: opts.min_mapq,
        single_end: molecule.is_single_end(),
        ..ParseOptions::default()
    };
    let cells = Arc::new(HashMap::from([(
        molecule.id.clone(),
        molecule.cell_barcode.clone(),
    )]));
    let contacts = core::parse_alignment_group_multi_with_options(
        &molecule.id,
        alignments,
        parse_config,
        &mut Statistics::default(),
        interned,
        &cells,
        &options,
    )
    .into_iter()
    .map(|p| Contact {
        pair: p.pair,
        sample: molecule.sample_id.clone(),
        umi: molecule.umi.clone(),
        raw_barcode: read.raw_barcode.clone(),
        raw_barcode_quality: read.raw_barcode_quality.clone(),
    })
    .collect();
    Ok(Processed {
        fragments: count,
        contacts,
    })
}
