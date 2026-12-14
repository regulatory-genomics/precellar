use std::{
    collections::{BTreeMap, HashMap},
    ops::Range,
    path::PathBuf,
    sync::{mpsc, Arc},
};

use anndata::{
    data::{
        utils::{from_csr_data, to_csr_data},
        Data, Mapping,
    },
    AnnData, AnnDataOp, ArrayData, AxisArraysOp, ElemCollectionOp,
};
use anndata_hdf5::H5;
use anyhow::{ensure, Result};
use bed_utils::extsort::{ExternalChunk, ExternalChunkBuilder};
use bitcode::{Decode, Encode};
use indexmap::IndexMap;
use indicatif::{ProgressBar, ProgressStyle};
use itertools::Itertools;
use log::info;
use nalgebra_sparse::CsrMatrix;
use noodles_sam::Header;
use polars::df;
use rayon::prelude::*;
use seqspec::ChemistryStrandedness;

use super::TxAligner;
use crate::{
    align::MultiMapR,
    genome::GenomeBaseIndex,
    qc::QcGeneQuant,
    spatial::{CidMatch, SpatialLayout},
    transcriptome::{GeneCounter, TxAlignment},
};

pub struct Quantifier {
    annotator: TxAligner,
    genes: IndexMap<String, String>,
    chunk_size: usize,
    pub temp_dir: Option<PathBuf>,
    pub num_threads: usize,
    spatial_layout: Option<Arc<SpatialLayout>>,
    pub spatial_provenance: String,
}

impl Quantifier {
    pub fn new(annotator: TxAligner) -> Result<Self> {
        let genes = annotator
            .transcripts()
            .map(|t| (t.gene_id.clone(), t.gene_name.clone()))
            .sorted_by(|a, b| a.1.cmp(&b.1)) // sort by gene names
            .collect();
        Ok(Self {
            annotator,
            genes,
            chunk_size: 10000000,
            num_threads: 16,
            temp_dir: None,
            spatial_layout: None,
            spatial_provenance: String::new(),
        })
    }

    pub fn with_spatial_layout(mut self, layout: Arc<SpatialLayout>) -> Self {
        self.spatial_layout = Some(layout);
        self
    }

    pub fn quantify<'a, I, P>(
        &'a self,
        header: &'a Header,
        records: I,
        output: P,
    ) -> Result<QcGeneQuant>
    where
        I: Iterator<Item = Vec<(Option<MultiMapR>, Option<MultiMapR>)>> + 'a,
        P: AsRef<std::path::Path>,
    {
        // The stream is consumed lazily inside the external sorter. Its end
        // marks the start of the `quantify` stage (sort collection, counting
        // and writing), which `end_quantify` closes after the output is written.
        let records = crate::timing::trace_tail(records);
        let mut qc = QcGeneQuant::default();
        let genome_index = GenomeBaseIndex::new(header);

        let mut umi_cache: ExternalChunkBuilder<Vec<Vec<(usize, u32)>>> =
            ExternalChunkBuilder::new(tempfile::tempfile()?, 3)?;
        let mut spliced_cache: ExternalChunkBuilder<Vec<Vec<(usize, u32)>>> =
            ExternalChunkBuilder::new(tempfile::tempfile()?, 3)?;
        let mut unspliced_cache: ExternalChunkBuilder<Vec<Vec<(usize, u32)>>> =
            ExternalChunkBuilder::new(tempfile::tempfile()?, 3)?;
        let mut ambiguous_cache: ExternalChunkBuilder<Vec<Vec<(usize, u32)>>> =
            ExternalChunkBuilder::new(tempfile::tempfile()?, 3)?;
        let mut coverage_cache: ExternalChunkBuilder<Vec<Vec<(usize, i32)>>> =
            ExternalChunkBuilder::new(tempfile::tempfile()?, 3)?;

        let adata: AnnData<H5> = AnnData::new(output)?;
        let num_cols = self.genes.len();

        let mut barcodes = Vec::new();
        let mut bins = Vec::new();

        let mut strandedness = ChemistryStrandedness::Unstranded;
        {
            // Align reads to transcripts
            let tx_alignments = self
                .annotator
                .align_with_strandedness(records, &mut qc, &mut strandedness)
                .flat_map(|aln| {
                if aln
                    .as_ref()
                    .and_then(|x| x.uniquely_mapped_gene())
                    .is_none()
                {
                    None
                } else {
                    aln
                }
            });

            let mut barcodes_seen = BarcodeTable::default();
            let sortable_aln = tx_alignments.map(|aln| match self.spatial_layout.as_deref() {
                Some(layout) => barcodes_seen.record_spatial(aln, layout),
                None => Ok(barcodes_seen.record(aln)),
            });
            let mut runs = sort_runs(sortable_aln, self.chunk_size, self.temp_dir.as_deref())?;

            let sty = ProgressStyle::with_template(
                "{percent}%|{wide_bar:.cyan/blue}| {human_pos:>}/{human_len:} [{elapsed}<{eta}, {per_sec}]",
            )
            .unwrap();
            let bar = ProgressBar::new(barcodes_seen.entries.iter().map(|x| x.count as u64).sum())
                .with_style(sty);

            info!("Generating gene counts ...");
            let entries = barcodes_seen.entries;
            let mut start = 0;
            while start < entries.len() {
                let alignments = {
                    let _span = crate::timing::stage(crate::timing::Stage::CountCollect);
                    let (end, count) = batch_end(&entries, start, self.num_threads * 1_000_000);
                    let range = start..end;
                    let alignments = collect_batch(&mut runs, &entries, range.clone())?;
                    barcodes.extend(
                        entries[range.clone()]
                            .iter()
                            .map(|entry| entry.name.clone()),
                    );
                    bins.extend(entries[range].iter().filter_map(|entry| entry.bin));
                    bar.inc(count as u64);
                    start = end;
                    alignments
                };
                let counts = {
                    let _span = crate::timing::stage(crate::timing::Stage::CellCount);
                    self.count_cells(&genome_index, alignments)?
                };
                let _span = crate::timing::stage(crate::timing::Stage::WriteCache);
                umi_cache.add(counts.umi).unwrap();
                spliced_cache.add(counts.spliced).unwrap();
                unspliced_cache.add(counts.unspliced).unwrap();
                ambiguous_cache.add(counts.ambiguous).unwrap();
                coverage_cache.add(counts.coverage).unwrap();
            }

            ensure!(
                runs.iter().all(|run| run.pending.is_none()),
                "unconsumed sort records"
            );
            bar.abandon();
        }

        if self.spatial_layout.is_some() {
            ensure!(
                !barcodes.is_empty(),
                "no spatial bins have gene counts; check CID, reference and strandedness"
            );
            qc.num_spatial_bins = Some(barcodes.len() as u64);
        }
        let _span = crate::timing::stage(crate::timing::Stage::WriteDisk);

        // AnnData's chunk writer needs a chunk to infer the matrix type and shape.
        let empty_chunk = barcodes.is_empty().then_some(());
        let empty_gene_chunk = || empty_chunk.map(|_| make_csr::<u32>(vec![], num_cols));

        let umi_count = umi_cache.finish()?.map(|x| {
            let x = x.unwrap();
            qc.num_unique_umi += x
                .iter()
                .flat_map(|x| x.iter().map(|(_, c)| *c as u64))
                .sum::<u64>();
            make_csr(x, num_cols)
        });
        adata.set_x_from_iter(umi_count.chain(empty_gene_chunk()))?;

        let spliced_count = spliced_cache.finish()?.map(|x| {
            let x = x.unwrap();
            qc.num_spliced += x
                .iter()
                .flat_map(|x| x.iter().map(|(_, c)| *c as u64))
                .sum::<u64>();
            make_csr(x, num_cols)
        });
        adata
            .layers()
            .add_iter("spliced", spliced_count.chain(empty_gene_chunk()))?;

        let unspliced_count = unspliced_cache.finish()?.map(|x| {
            let x = x.unwrap();
            qc.num_unspliced += x
                .iter()
                .flat_map(|x| x.iter().map(|(_, c)| *c as u64))
                .sum::<u64>();
            make_csr(x, num_cols)
        });
        adata
            .layers()
            .add_iter("unspliced", unspliced_count.chain(empty_gene_chunk()))?;

        let ambiguous_count = ambiguous_cache.finish()?.map(|x| {
            let x = x.unwrap();
            qc.num_ambiguous += x
                .iter()
                .flat_map(|x| x.iter().map(|(_, c)| *c as u64))
                .sum::<u64>();
            make_csr(x, num_cols)
        });
        adata
            .layers()
            .add_iter("ambiguous", ambiguous_count.chain(empty_gene_chunk()))?;

        let coverage = coverage_cache.finish()?.map(|x| {
            let x = x.unwrap();
            make_csr(x, genome_index.len())
        });
        adata.obsm().add_iter(
            "fragment_single",
            coverage.chain(empty_chunk.map(|_| make_csr::<i32>(vec![], genome_index.len()))),
        )?;

        adata
            .uns()
            .add("reference_sequences", genome_index.get_chrom_sizes())?;
        let opts = self.annotator.opts();
        let strandedness = match strandedness {
            ChemistryStrandedness::Forward => "forward",
            ChemistryStrandedness::Reverse => "reverse",
            ChemistryStrandedness::Unstranded => "unstranded",
        };
        let provenance = HashMap::<String, Data>::from([
            (
                "precellar_version".into(),
                env!("CARGO_PKG_VERSION").to_owned().into(),
            ),
            ("junction_tolerance".into(), opts.junction_tolerance.into()),
            (
                "micro_intron_length".into(),
                opts.micro_intron_length.into(),
            ),
            ("min_intron_overlap".into(), opts.min_intron_overlap.into()),
            ("strandedness".into(), strandedness.to_owned().into()),
            (
                "layer_semantics".into(),
                "X == spliced + unspliced + ambiguous".to_owned().into(),
            ),
        ]);
        adata
            .uns()
            .add("precellar_quantification", Mapping::from(provenance))?;
        adata.set_obs_names(barcodes.into())?;
        if let Some(layout) = &self.spatial_layout {
            layout.write_metadata(&adata, &bins, &self.spatial_provenance)?;
        }
        adata.set_var_names(self.genes.keys().map(|g| g.clone()).collect())?;
        adata.set_var(df!(
            "gene_name" => self.genes.values().map(|g| g.clone()).collect::<Vec<_>>()
        )?)?;

        adata.close()?;
        crate::timing::end_quantify();
        Ok(qc)
    }

    /// Counts a batch of cells, one entry per cell in each returned vector.
    fn count_cells(
        &self,
        index: &GenomeBaseIndex,
        alignments: Vec<CellAlignments>,
    ) -> Result<CellCounts> {
        let per_cell: Result<Vec<_>> = crate::threads::run(|| {
            alignments
                .into_par_iter()
                .map(|parts| {
                    if self.spatial_layout.is_some() {
                        return count_spatial_row(index, &parts, &self.genes);
                    }
                    let umi_group =
                        GeneCounter::from_alignments(parts.iter().flatten(), &self.genes);
                    let coverage = index.count_fragments(umi_group.to_fragments());
                    Ok((
                        umi_group.to_counts(),
                        umi_group.to_spliced_counts(),
                        coverage,
                    ))
                })
                .collect()
        });

        let mut counts = CellCounts::default();
        for (umi, spliced, coverage) in per_cell? {
            counts.umi.push(umi);
            counts.spliced.push(spliced.spliced);
            counts.unspliced.push(spliced.unspliced);
            counts.ambiguous.push(spliced.ambiguous);
            counts.coverage.push(coverage);
        }
        Ok(counts)
    }
}

/// Counts for a batch of cells, each vector holding one entry per cell.
#[derive(Default)]
struct CellCounts {
    umi: Vec<Vec<(usize, u32)>>,
    spliced: Vec<Vec<(usize, u32)>>,
    unspliced: Vec<Vec<(usize, u32)>>,
    ambiguous: Vec<Vec<(usize, u32)>>,
    coverage: Vec<Vec<(usize, i32)>>,
}

#[derive(Default)]
struct BarcodeTable {
    ids: HashMap<String, u32>,
    bin_ids: HashMap<(u32, u32), u32>,
    entries: Vec<BarcodeEntry>,
}

struct BarcodeEntry {
    name: String,
    bin: Option<(u32, u32)>,
    count: usize,
}

impl BarcodeTable {
    fn record_spatial(
        &mut self,
        alignment: TxAlignment,
        layout: &SpatialLayout,
    ) -> Result<SortableAlignment> {
        let CidMatch::Position(x, y) =
            layout.locate(alignment.barcode().unwrap_or_default().as_bytes())
        else {
            anyhow::bail!("quantification received a CID not uniquely mapped to layout");
        };
        let bin = layout.bin(x, y);
        let barcode_id = match self.bin_ids.get(&bin) {
            Some(&id) => id,
            None => {
                let id = u32::try_from(self.entries.len())?;
                self.bin_ids.insert(bin, id);
                self.entries.push(BarcodeEntry {
                    name: format!("bin:{}:{}", bin.0, bin.1),
                    bin: Some(bin),
                    count: 0,
                });
                id
            }
        };
        self.entries[barcode_id as usize].count += 1;
        Ok(SortableAlignment {
            barcode_id,
            alignment,
        })
    }

    fn record(&mut self, alignment: TxAlignment) -> SortableAlignment {
        let barcode = alignment
            .barcode()
            .expect("quantification input must have a barcode");
        let barcode_id = match self.ids.get(barcode) {
            Some(&id) => id,
            None => {
                let id = u32::try_from(self.entries.len()).expect("too many barcode IDs");
                self.ids.insert(barcode.to_owned(), id);
                self.entries.push(BarcodeEntry {
                    name: barcode.to_owned(),
                    bin: None,
                    count: 0,
                });
                id
            }
        };
        self.entries[barcode_id as usize].count += 1;
        SortableAlignment {
            barcode_id,
            alignment,
        }
    }
}

// Both the table and the runs use the same ID order. A cell larger than the
// target occupies its own batch instead of being split across two batches.
fn batch_end(entries: &[BarcodeEntry], start: usize, target: usize) -> (usize, usize) {
    let mut end = start + 1;
    let mut count = entries[start].count;
    while end < entries.len() && entries[end].count <= target.saturating_sub(count) {
        count += entries[end].count;
        end += 1;
    }
    (end, count)
}

#[derive(Encode, Decode)]
struct SortableAlignment {
    barcode_id: u32,
    alignment: TxAlignment,
}

struct SortedRun {
    chunk: ExternalChunk<SortableAlignment>,
    pending: Option<SortableAlignment>,
}

impl SortedRun {
    fn read_batch(&mut self, range: &Range<usize>) -> Result<Vec<(usize, Vec<TxAlignment>)>> {
        let mut groups: Vec<(usize, Vec<TxAlignment>)> = Vec::new();
        while let Some(record) = self
            .pending
            .take()
            .map(Ok)
            .or_else(|| self.chunk.next())
            .transpose()?
        {
            let id = record.barcode_id as usize;
            if id >= range.end {
                self.pending = Some(record);
                break;
            }
            ensure!(id >= range.start, "sort record precedes the current batch");
            match groups.last_mut() {
                Some((last_id, records)) if *last_id == id => records.push(record.alignment),
                _ => groups.push((id, vec![record.alignment])),
            }
        }
        Ok(groups)
    }
}

// One cell may have a group from each run. Move only these group descriptors;
// cell counting traverses their records directly instead of copying them.
type CellAlignments = Vec<Vec<TxAlignment>>;

fn collect_batch(
    runs: &mut [SortedRun],
    entries: &[BarcodeEntry],
    range: Range<usize>,
) -> Result<Vec<CellAlignments>> {
    let groups: Vec<_> = crate::threads::run(|| {
        runs.par_iter_mut()
            .map(|run| run.read_batch(&range))
            .collect::<Result<_>>()
    })?;
    let mut cells: Vec<CellAlignments> = (0..range.len()).map(|_| Vec::new()).collect();
    for (id, records) in groups.into_iter().flatten() {
        cells[id - range.start].push(records);
    }
    for (cell, entry) in cells.iter().zip(&entries[range]) {
        ensure!(
            cell.iter().map(Vec::len).sum::<usize>() == entry.count,
            "unexpected number of alignments for {}",
            entry.name
        );
    }
    Ok(cells)
}

fn sort_runs(
    alignments: impl Iterator<Item = Result<SortableAlignment>>,
    chunk_size: usize,
    temp_dir: Option<&std::path::Path>,
) -> Result<Vec<SortedRun>> {
    // Spill in the background while the caller feeds the pipeline. Bound the
    // number of in-flight buffers, each of which holds up to one full sort run.
    let max_in_flight = crate::threads::current_num_threads().min(4);
    let pool = crate::threads::build_pool(max_in_flight)?;
    let temp_dir = temp_dir.map_or_else(tempfile::tempdir, tempfile::tempdir_in)?;
    let (tx, rx) = mpsc::channel();
    let mut runs = Vec::new();
    let mut in_flight = 0;
    let mut buffer = Vec::new();

    let submit = |mut records: Vec<SortableAlignment>| {
        let tx = tx.clone();
        let path = temp_dir.path().to_owned();
        pool.spawn(move || {
            let result = (|| -> Result<_> {
                records.sort_unstable_by_key(|record| record.barcode_id);
                let mut builder = ExternalChunkBuilder::new(tempfile::tempfile_in(path)?, 2)?;
                for record in records {
                    builder.add(record)?;
                }
                Ok(SortedRun {
                    chunk: builder.finish()?,
                    pending: None,
                })
            })();
            let _ = tx.send(result);
        });
    };

    for record in alignments {
        buffer.push(record?);
        if buffer.len() >= chunk_size {
            submit(std::mem::take(&mut buffer));
            in_flight += 1;
            if in_flight == max_in_flight {
                runs.push(rx.recv()??);
                in_flight -= 1;
            }
        }
    }
    if !buffer.is_empty() {
        submit(buffer);
    }
    drop(tx);
    for result in rx {
        runs.push(result?);
    }
    Ok(runs)
}

fn make_csr<T>(data: Vec<Vec<(usize, T)>>, num_cols: usize) -> ArrayData
where
    ArrayData: From<CsrMatrix<T>>,
    ArrayData: From<anndata::data::CsrNonCanonical<T>>,
{
    let (nrows, ncols, indptr, indices, data) = to_csr_data(data, num_cols);
    from_csr_data(nrows, ncols, indptr, indices, data).unwrap()
}

fn count_spatial_row(
    index: &GenomeBaseIndex,
    parts: &CellAlignments,
    genes: &IndexMap<String, String>,
) -> Result<(Vec<(usize, u32)>, super::SplicedCounts, Vec<(usize, i32)>)> {
    // shortcut: one bin stays in RAM; stream CID groups if large bins exceed the batch budget.
    let mut cids = BTreeMap::<&str, Vec<&TxAlignment>>::new();
    for aln in parts.iter().flatten() {
        cids.entry(aln.barcode().unwrap()).or_default().push(aln);
    }
    let (mut umi, mut spliced, mut unspliced, mut ambiguous) = (
        BTreeMap::new(),
        BTreeMap::new(),
        BTreeMap::new(),
        BTreeMap::new(),
    );
    let mut coverage = BTreeMap::<usize, i32>::new();
    for group in cids.values() {
        let counter = GeneCounter::from_alignments(group.iter().copied(), genes);
        add_counts(&mut umi, counter.to_counts())?;
        let layers = counter.to_spliced_counts();
        add_counts(&mut spliced, layers.spliced)?;
        add_counts(&mut unspliced, layers.unspliced)?;
        add_counts(&mut ambiguous, layers.ambiguous)?;
        for (col, count) in index.count_fragments(counter.to_fragments()) {
            let value = coverage.entry(col).or_default();
            *value = value
                .checked_add(count)
                .ok_or_else(|| anyhow::anyhow!("spatial coverage overflow"))?;
        }
    }
    Ok((
        umi.into_iter().collect(),
        super::SplicedCounts {
            spliced: spliced.into_iter().collect(),
            unspliced: unspliced.into_iter().collect(),
            ambiguous: ambiguous.into_iter().collect(),
        },
        coverage.into_iter().filter(|(_, v)| *v != 0).collect(),
    ))
}

fn add_counts(dest: &mut BTreeMap<usize, u32>, counts: Vec<(usize, u32)>) -> Result<()> {
    for (gene, count) in counts {
        let value = dest.entry(gene).or_default();
        *value = value
            .checked_add(count)
            .ok_or_else(|| anyhow::anyhow!("spatial gene count overflow"))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::transcriptome::align::{AlignType, SplicedRecord};

    fn read(barcode: &str, umi: &str) -> TxAlignment {
        TxAlignment::SeAligned {
            read: SplicedRecord::for_test("chr1", vec![(0, 10)]),
            alignment: vec![("tx1".into(), AlignType::Exonic)],
            gene_id: "gene1".into(),
            barcode: barcode.into(),
            umi: Some(umi.into()),
        }
    }

    #[test]
    fn spatial_quantification_deduplicates_within_cid_not_bin() -> Result<()> {
        use noodles_sam::header::record::value::{map::ReferenceSequence, Map};
        let header = Header::builder()
            .add_reference_sequence("chr1", Map::<ReferenceSequence>::new(100.try_into()?))
            .build();
        let index = GenomeBaseIndex::new(&header);
        let genes = IndexMap::from([("gene1".into(), "Gene1".into())]);
        let parts = vec![
            vec![read("CID1", "CCCCCCCCCC"), read("CID2", "CCCCCCCCCC")],
            vec![read("CID1", "CCCCCCCCCC"), read("CID1", "CCCCCCCCCT")],
        ];
        let (counts, layers, coverage) = count_spatial_row(&index, &parts, &genes)?;
        assert_eq!(counts, [(0, 2)]);
        assert_eq!(layers.spliced, [(0, 2)]);
        assert!(layers.unspliced.is_empty() && layers.ambiguous.is_empty());
        assert!(!coverage.is_empty());
        Ok(())
    }

    #[test]
    fn spatial_quantification_groups_across_sort_runs_and_checks_overflow() -> Result<()> {
        use noodles_sam::header::record::value::{map::ReferenceSequence, Map};
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("mask.h5");
        crate::spatial::test_mask(
            &path,
            &[0, 0, 25, 500],
            (2, 52, 1),
            &[(0, 1, 1), (1, 49, 2), (0, 50, 3)],
        )?;
        let layout = SpatialLayout::stereo_seq(path, 50)?;
        let mut table = BarcodeTable::default();
        let cid1 = "CAAAAAAAAAAAAAAAAAAAAAAAA";
        let cid2 = "TAAAAAAAAAAAAAAAAAAAAAAAA";
        let cid3 = "GAAAAAAAAAAAAAAAAAAAAAAAA";
        let mut runs = sort_runs(
            [cid1, cid2, cid3, cid1, cid2, cid3]
                .into_iter()
                .map(|cid| table.record_spatial(read(cid, "CCCCCCCCCC"), &layout)),
            2,
            None,
        )?;
        assert_eq!(runs.len(), 3);
        assert_eq!(
            table
                .entries
                .iter()
                .map(|e| e.name.as_str())
                .collect::<Vec<_>>(),
            ["bin:0:0", "bin:1:0"]
        );
        let header = Header::builder()
            .add_reference_sequence("chr1", Map::<ReferenceSequence>::new(100.try_into()?))
            .build();
        let index = GenomeBaseIndex::new(&header);
        let genes = IndexMap::from([("gene1".into(), "Gene1".into())]);
        let rows = collect_batch(&mut runs, &table.entries, 0..1)?;
        assert_eq!(count_spatial_row(&index, &rows[0], &genes)?.0, [(0, 2)]);
        let rows = collect_batch(&mut runs, &table.entries, 1..2)?;
        assert_eq!(count_spatial_row(&index, &rows[0], &genes)?.0, [(0, 1)]);
        let mut counts = BTreeMap::from([(0, u32::MAX)]);
        assert!(add_counts(&mut counts, vec![(0, 1)]).is_err());
        Ok(())
    }

    #[test]
    fn collect_across_runs_and_batch_boundaries() -> Result<()> {
        let mut table = BarcodeTable::default();
        // The first cell spans three runs, and the second spans two. The
        // first run has to retain its next cell when batch one stops.
        let input = [
            ("TTTT", "AAAA"),
            ("AAAA", "GGGG"),
            ("TTTT", "AAAA"),
            ("CCCC", "TTTT"),
            ("TTTT", "AAAT"),
            ("AAAA", "GGGG"),
        ];
        let mut runs = sort_runs(
            input
                .into_iter()
                .map(|(bc, umi)| Ok(table.record(read(bc, umi)))),
            2,
            None,
        )?;
        assert_eq!(runs.len(), 3);
        let entries = table.entries;
        assert_eq!(
            entries.iter().map(|x| x.name.as_str()).collect::<Vec<_>>(),
            ["TTTT", "AAAA", "CCCC"]
        );
        assert_eq!(batch_end(&entries, 0, 3), (1, 3));
        assert_eq!(batch_end(&entries, 0, 2), (1, 3));
        assert_eq!(batch_end(&entries, 1, 3), (3, 3));

        let first = collect_batch(&mut runs, &entries, 0..1)?;
        assert_eq!(first[0].len(), 3);
        let genes = IndexMap::from([("gene1".into(), "gene1".into())]);
        let count = GeneCounter::from_alignments(first[0].iter().flatten(), &genes);
        assert_eq!(count.to_counts(), [(0, 1)]);
        let rest = collect_batch(&mut runs, &entries, 1..3)?;
        assert_eq!(rest.iter().map(|x| x.len()).collect::<Vec<_>>(), [2, 1]);
        assert!(runs.iter().all(|run| run.pending.is_none()));
        Ok(())
    }

    #[test]
    fn no_runs_for_empty_input() -> Result<()> {
        assert!(sort_runs(std::iter::empty(), 2, None)?.is_empty());
        Ok(())
    }

    #[test]
    fn empty_quantification_writes_provenance_and_empty_layers() -> Result<()> {
        use crate::transcriptome::{Exon, Exons, Transcript, TxAlignOpts};
        use anndata::Backend;
        use noodles_sam::header::record::value::{map::ReferenceSequence, Map};

        let header = Header::builder()
            .add_reference_sequence("chr1", Map::<ReferenceSequence>::new(100.try_into()?))
            .build();
        let tx = Transcript {
            id: "tx1".into(),
            chrom: "chr1".into(),
            start: 0,
            end: 50,
            strand: bed_utils::bed::Strand::Forward,
            gene_id: "gene1".into(),
            gene_name: "Gene1".into(),
            exons: Exons(vec![Exon { start: 0, end: 50 }]),
        };
        let opts = TxAlignOpts {
            micro_intron_length: 12,
            junction_tolerance: 4,
            min_intron_overlap: 5,
        };
        let annotator =
            TxAligner::new(vec![tx], header.clone(), Some(ChemistryStrandedness::Forward))
                .with_opts(opts);
        let quantifier = Quantifier::new(annotator)?;
        let dir = tempfile::tempdir()?;
        let output = dir.path().join("empty.h5ad");
        quantifier.quantify(&header, std::iter::empty(), &output)?;

        let adata: AnnData<H5> = AnnData::open(H5::open(&output)?)?;
        assert_eq!(adata.n_obs(), 0);
        assert_eq!(adata.n_vars(), 1);
        let f = hdf5_metno::File::open(&output)?;
        assert!(f.link_exists("uns/precellar_quantification/precellar_version"));
        assert!(f.link_exists("uns/precellar_quantification/layer_semantics"));
        assert_eq!(
            f.dataset("uns/precellar_quantification/junction_tolerance")?
                .read_scalar::<u64>()?,
            4
        );
        assert_eq!(
            f.dataset("uns/precellar_quantification/micro_intron_length")?
                .read_scalar::<u64>()?,
            12
        );
        let strandedness: hdf5_metno::types::VarLenUnicode = f
            .dataset("uns/precellar_quantification/strandedness")?
            .read_scalar()?;
        assert_eq!(strandedness.as_str(), "forward");
        Ok(())
    }
}
