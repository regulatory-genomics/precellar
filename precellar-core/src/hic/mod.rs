//! Optional Hi-C application path. Algorithms are owned by hic-tailor-core.
mod align;
mod config;
mod input;
mod output;
mod sort;

pub use config::{HicRunConfig, Input, Options, Output, Reference, RunReport};
pub use hic_tailor_core as core;

use crate::align::{Minimap2Aligner, Minimap2Opts};
use anyhow::Result;
use hic_tailor_core::enzyme::site_strings_to_ligation_motifs;
use rayon::prelude::*;

/// Run Hi-C without importing the standalone hic-tailor application.
pub fn run(config: HicRunConfig) -> Result<RunReport> {
    run_with_check(config, &mut || Ok(()))
}

/// Run with a cooperative cancellation/error check between batches and before publication.
pub fn run_with_check(
    config: HicRunConfig,
    check: &mut dyn FnMut() -> Result<()>,
) -> Result<RunReport> {
    config.validate()?;
    check()?;
    crate::threads::with_threads(config.threads, || run_inner(config, check))?
}

fn run_inner(config: HicRunConfig, check: &mut dyn FnMut() -> Result<()>) -> Result<RunReport> {
    let preset = if config.reference.aligner == "minimap2-sr" {
        minimap2::Preset::Sr
    } else {
        minimap2::Preset::MapOnt
    };
    let aligner =
        Minimap2Aligner::new(Minimap2Opts::new(config.reference.path.clone()).with_preset(preset))?;
    let digester = if config.hic.cut {
        Some(core::Digester::new(&site_strings_to_ligation_motifs(
            &config.hic.enzymes,
        ))?)
    } else {
        None
    };
    let mut source = input::Source::new(config.input.clone(), config.hic.batch_size)?;
    let parse_config = core::Config {
        min_mapq: config.hic.min_mapq,
        fragment_map: config
            .reference
            .fragments_bed
            .as_deref()
            .map(input::fragment_map)
            .transpose()?,
        ..core::Config::default()
    };
    let interned = core::InternedStrings::default();
    let mut sorted = sort::Sorter::new(config.hic.sort_run_records)?;
    let mut report = RunReport::default();
    while let Some(batch) = source.next(config.hic.batch_size)? {
        check()?;
        report.molecules += batch.len() as u64;
        let processed: Vec<_> = crate::threads::run(|| {
            batch
                .par_iter()
                .map_init(
                    || aligner.clone(),
                    |aligner, read| {
                        align::process(
                            read,
                            aligner,
                            &config.hic,
                            digester.as_ref(),
                            &parse_config,
                            &interned,
                        )
                    },
                )
                .collect()
        });
        for processed in processed {
            let processed = processed?;
            report.fragments += processed.fragments as u64;
            report.discarded_molecules += u64::from(processed.fragments == 0);
            for contact in processed.contacts {
                sorted.push(contact)?;
            }
        }
    }
    report.fastq = source.finish()?;
    check()?;
    output::write(sorted, &config, aligner.get_header(), &mut report, check)?;
    Ok(report)
}
