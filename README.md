# Universal Single-Cell Genomics Preprocessing package

![PyPI](https://img.shields.io/pypi/v/precellar)
![PyPI - Downloads](https://img.shields.io/pypi/dm/precellar)
![Continuous integration](https://github.com/regulatory-genomics/precellar/workflows/test-python-package/badge.svg)
![GitHub Repo stars](https://img.shields.io/github/stars/regulatory-genomics/precellar?style=social)

This tool is an automated pipeline for preprocessing single-cell genomics data.
It is designed to take raw data (fastq files) from a variety of single-cell genomics
platforms and a seqspec file as input, and output a count matrix (RNA) or a fragment file (ATAC)
for downstream analysis. The seqspec files for common platforms can be found here: https://github.com/IGVF/seqspec.

Stereo-seq spatial RNA can use the same pipeline with `modality="spatial"` and
`GeneQuantificationSink(layout=SpatialLayout.stereo_seq(...))`. The initial
CID25/UMI10 profile supports exact chip-mask mapping and bin1/binN raw-count
H5AD output. See [Spatial processing](docs/spatial.md) for supported formats,
coordinate conventions, resource limits, and verification.

In addition to FASTQ, precellar can consume lossless SeqArc archives. SeqArc
archives containing R1/R2 and index reads are declared as grouped seqspec
inputs; see [SeqArc input](seqarc.md) for the supported YAML format and archive
requirements.

## Installation

### Stable version

```
pip install precellar
```

### Development version

```
pip install 'git+https://github.com/regulatory-genomics/precellar.git'
```

CI builds also need a repository secret named `UCF_REPO_TOKEN` with read access
to the private UCF repository. The Rust setup action rewrites the pinned SSH
dependency to authenticated HTTPS before Cargo resolves it.

## AI Agent Skill

`precellar` provides a dedicated AI agent skill ([`skills/precellar-usage`](https://github.com/regulatory-genomics/precellar/tree/main/skills/precellar-usage)) that helps coding agents configure and run `precellar` workflows end-to-end:

- **Identify library structure**: infer short-read or long-read library layouts from a description, diagram image, or a small FASTQ sample (`precellar.utils.inspect_fastq`).
- **Author & validate `seqspec` files**: start from the templates shipped in [`skills/precellar-usage/templates/`](https://github.com/regulatory-genomics/precellar/tree/main/skills/precellar-usage/templates) (`update_region`, `add_illumina_reads` / `add_long_reads`), check structural constraints (`assay.validate()`), and preview read slicing and barcode hit rates without running alignment (`FastqPipeline.preview()`).
- **Generate preprocessing scripts**: write runnable Python scripts with small-sample trial runs (`FastqPipeline.with_max_reads()`).
- **Diagnose QC reports**: inspect `qc.json` and flag likely configuration or data issues (misformed read structure, low valid barcode fraction, flipped `chemistry_strandedness`, etc.).

### Install the skill

We recommend installing the skill **per analysis project** (e.g., into `.agents/skills/` or `.claude/skills/` inside your project directory) rather than globally, so it stays scoped to projects using `precellar`.

Using the `skills` CLI:

```bash
npx skills add regulatory-genomics/precellar
```

Or without Node.js, fetch only the skill directory into your project:

```bash
git clone --depth 1 --filter=blob:none --sparse https://github.com/regulatory-genomics/precellar.git /tmp/precellar-skill
git -C /tmp/precellar-skill sparse-checkout set skills/precellar-usage
mkdir -p .agents/skills
cp -r /tmp/precellar-skill/skills/precellar-usage .agents/skills/
rm -rf /tmp/precellar-skill
```

### Usage

Once installed in your project, invoke the skill in your AI agent prompt. Choose the pattern that matches your workflow:

**1. Standard or published protocol** (templates in [`skills/precellar-usage/templates/`](skills/precellar-usage/templates/) or well-known chemistries such as Drop-seq / CEL-Seq2 / inDrops):

```text
Use the `precellar-usage` skill to configure and run a 20,000-read trial for my 10x 3' v3 scRNA-seq data:
- FASTQs: /path/to/R1.fastq.gz, /path/to/R2.fastq.gz
- Reference: /path/to/STAR_index
- Output dir: ./out (generate assay.yaml, run.py, matrix.h5ad, and qc.json)
```

**2. Custom or newly developed protocol** (describe the 5'→3' layout, attach a library diagram image, or paste the protocol's Methods text):

```text
Use the `precellar-usage` skill to build a custom seqspec and preprocessing script for my new scRNA-seq protocol:
- Library layout (5'->3'): P5 - TruSeqR1 - BC1(8) - linker(ACGT...) - BC2(8) - UMI(10) - polyT - cDNA - TruSeqR2 - P7
  (or attach a library diagram image / paste the Methods section)
- Modality: RNA (chemistry_strandedness: forward / reverse / unstranded, or "unsure")
- Whitelist: /path/to/bc1.txt, /path/to/bc2.txt (or "no whitelist")
- FASTQs: /path/to/R1.fastq.gz, /path/to/R2.fastq.gz
- Reference: /path/to/STAR_index
- Output dir: ./out
Inspect the FASTQs to verify offsets and fixed sequences, validate and preview the seqspec, then run a 20,000-read trial and summarize QC.
```

> [!TIP]
> **Missing or uncertain details are fine.** If you are unsure about read lengths, linker offsets, Illumina I2 strand orientation, or RNA strandedness, just say so — the skill verifies them automatically via `inspect_fastq`, `FastqPipeline.preview()`, and the 20,000-read trial QC.
> For RNA assays, `chemistry_strandedness` specifies the strand orientation of the sequenced read relative to the original mRNA (`forward`, `reverse` for most 10x 3' kits, or `unstranded` for e.g. Smart-seq2; see [seqspec Guide](docs/seqspec-guide.md#chemistry_strandedness)). If set incorrectly, `frac_antisense` in the trial QC flags it immediately.

**3. Diagnose a failing run or anomalous QC report**:

```text
Use the `precellar-usage` skill to diagnose why my run has low valid barcodes or high antisense reads using ./out/assay.yaml, ./out/run.py, and ./out/qc.json, fix the root cause, and re-run a 20,000-read trial.
```

## Quickstart

Alignment uses the chainable `FastqPipeline -> AlignmentJob -> Sink` API. See
[Alignment Pipeline API](docs/alignment_pipeline.md) for full configuration,
aligners, sinks, middleware, QC reports, and long-read/multi-sample recipes.
Additional protocol-specific examples (sci-RNA-seq3, MARS-seq, DNBelab C4,
dscATAC, scifi-ATAC, 10x Multiome, SHARE-seq, SNARE-seq, Droplet Paired-Tag)
and `seqspec` templates live in
[`skills/precellar-usage/references/examples.md`](skills/precellar-usage/references/examples.md)
and [`skills/precellar-usage/templates/`](skills/precellar-usage/templates/).

> [!NOTE]
> Replace the reference genome index paths below with your local paths.
> STAR indexes for human and mouse can be downloaded from
> [10x Genomics](https://www.10xgenomics.com/support/software/cell-ranger/downloads#reference-downloads).
> `BwaMem2`, `MiniBwa`, and `Minimap2` can build persistent indexes automatically when `fasta=` is provided.

### UCF output

`ScAtacUcfSink` and `ScRnaUcfSink` write UCF directly from the alignment stream.
There is no intermediate fragment TSV or BAM, so the conversion costs one extra
external sort rather than a full write/read/compress cycle.

The downstream producer contract is recorded in
[`docs/ucf-contract.md`](docs/ucf-contract.md).

```python
# scATAC: genome-major fragments in scATAC UCF v2
atac_qc = (
    precellar.FastqPipeline(atac_assay)
    .align_with(precellar.aligners.BwaMem2("/data/Public/BWA_MEM2_index/GRCh38"))
    .run_sink(
        precellar.sinks.ScAtacUcfSink(
            "sample.sc-atac.v2.ucf",
            compute_snv=True,   # optional: writes sample.sc-atac.v2.ucf.snv.tsv.zst
        )
    )
)

# scRNA: cell-aware alignments in scRNA UCF (family sc_rna_alignment)
rna_qc = (
    precellar.FastqPipeline(rna_assay, modality="rna")
    .align_with(precellar.aligners.Star("STAR_reference/refdata-gex-GRCh38-2024-A"))
    .run_sink(precellar.sinks.ScRnaUcfSink("sample.sc-rna.ucf", storage="v2"))
)
```

Both sinks take **exactly one assay per output**; the assay id becomes the UCF
sample id. Cell dictionaries contain observed barcodes only. Smart-seq and
other UMI-free libraries keep an explicit "no UMI" sentinel in the scRNA payload.

Outputs are staged in the destination directory and moved into place only after
every section and sidecar is written, so a failed run leaves no file at the
requested path. A missing `temp_dir` is created instead of failing.

`ScRnaUcfSink` makes record retention explicit:

| Option | Default | Meaning |
|---|---|---|
| `alignments` | `"primary"` | Store primary alignments only, or `"all"` mapped alignments. |
| `on_missing_barcode` | `"drop"` | Skip and count mapped records without `CB`, or `"error"`. |
| `chunk_rows` | `65536` | Rows per independently decodable UCF chunk. |
| `sort_chunk_size` | `1000000` | Records buffered in memory before an external-sort run spills to disk. |
| `zstd_level` | `19` | Compression level for the alignment UCF. Lower it for faster writes. |
| `storage` | `"v1"` | `"v1"` writes `sc_rna_alignment_v1` (fixed 48-byte rows). `"v2"` writes chunked columns with packed UMIs. |
| `block_size_bp` | `8388608` | v2 genomic block used by the layout and the start-offset column. |
| `cell_tile_size` | `4096` | v2 cell tile; rows store a `u16` rank inside the tile. Must not exceed 65536. |
| `has_mate_columns` | `True` | v2 emits mate columns. Set `False` for single-end data; a paired row then fails instead of dropping its mate. |
| `has_template_length_column` | `True` | v2 emits a template-length column; same rule as `has_mate_columns`. |

For representable records, `storage="v2"` writes the same logical information
(exact CIGAR, aligned blocks, flags, NH, MAPQ, cell barcode, exact UMI, optional
mate/template). It changes the physical layout:

- rows are sorted by `(chromosome, genomic block, cell tile, start, cell rank, UMI)`;
- block and CIGAR offsets are derived from per-row counts instead of stored;
- start deltas, block gaps/spans, and exact CIGAR operations use ULEB128, cell
  ranks are bit-packed, and gap kinds use a 2-bit stream;
- a chunk-local exact CIGAR/block template table is used when it is smaller than
  the inline streams;
- canonical uppercase 12 bp A/C/G/T UMIs are stored as 24-bit codes; every other
  sequence, including lowercase, keeps its exact bytes in an exception table;
- aligned blocks keep an exact gap type (`D` versus `N`) in the block encoding.

Omitting the mate or template-length column is only allowed when no row needs
it; a paired row or a nonzero template length is rejected instead of dropped.

The SNV evidence sidecar is written in the same order as the alignment file for
both storage versions, so `row_index` stays a valid link.
New production examples explicitly select v2; the public default remains v1.
Both versions are already sorted/indexed. Rewriting an existing atlas requires
a separate matched-layout measurement, not an assumption that v1 is unindexed.
**Current v2 stores at most 255 CIGAR operations and 255 aligned blocks per
alignment.** More complex records fail instead of being truncated or dropped.
Use v1 for long-read production that exceeds these limits. The attempted
Hipp_SN_m1_ONT_Run2 migration exposed this limit, so no atlas-wide migration or
general long-read v2 recommendation is made.

`scripts/verify_rna_ucf_contract.py` checks the actual built Python sink with
synthetic FASTQs and Minimap2, forced external-sort spills and small chunks.
It requires `--module` (the fresh `libprecellar.so`), `--probe` (a native family
reader supporting `dump`/`query`) and a new `--output-dir`. It checks exact
logical records, duplicate retention, local indexed access and a nonempty SNV
sidecar whose row index changes correctly after v2 reorder.

The QC report counts `records_stored`, `records_unmapped`,
`records_secondary`, `records_supplementary`, `records_missing_barcode`,
`records_missing_reference`, and `records_empty_cigar`, so no record disappears
without a number.

`ScAtacUcfSink` takes the same `chunk_rows`/`sort_chunk_size` pair.

`ScAtacUcfSink` keeps the standard scATAC UCF contract. Unless
`compute_snv=True`, no SNV work is done. When enabled, SNVs are written to a
zstd TSV sidecar with the same columns as `FragmentsSink(compute_snv=True)`, so
existing UCF readers do not pay for variable-length SNV data.

`ScRnaUcfSink(compute_snv=True)` writes a row-aligned `sc_rna_evidence_v1`
sidecar (`<output>.evidence.tsv.zst`) in the same pass. Each line is one
substitution, insertion, or deletion:

```
row_index  read_pos  ref_offset  op  ref_base  read_base  base_qual
```

`row_index` is the 0-based ordinal of the stored alignment in UCF order, so the
sidecar links to the UCF without widening its 48-byte row. `read_pos` is the
position in the original read, `ref_offset` is relative to the alignment start,
and `op` is `X`, `I`, or `D`. Rows with no events are omitted. Evidence comes
from `MD:Z` plus CIGAR, sequence, and base qualities; `min_base_qual` can drop
low-quality events at write time. This is raw evidence, not a genotype call.

### Gene Expression

`GeneQuantificationSink` normally reads transcript annotation from the
configured STAR aligner. To quantify RNA alignments produced by another
aligner, such as long-read Minimap2, provide a STAR index containing
`geneInfo.tab`, `transcriptInfo.tab`, `exonInfo.tab`, `chrNameLength.txt`
and `chrStart.txt` explicitly:

Build the aligner and STAR indexes from the same reference FASTA, and ensure the
GTF uses matching chromosome names. Reference names and lengths are validated
before reads are processed, so mismatches such as `chr1` versus `1` fail
immediately instead of inflating intergenic reads.

```python
rna_qc = (
    precellar.FastqPipeline(assay, modality="rna")
    .align_with(
        precellar.aligners.Minimap2(
            "GRCh38.splice_hq.mmi",
            preset="splice:hq",
            build_if_missing=False,
        )
    )
    .run_sink(
        precellar.sinks.GeneQuantificationSink(
            "gene_matrix.h5ad",
            strandedness="reverse",
            transcriptome_index="GRCh38_STAR_index",
        )
    )
)
```

### 10x scRNA-seq v3

```python
import precellar

assay = precellar.Assay(
    "https://raw.githubusercontent.com/regulatory-genomics/precellar/refs/heads/main/skills/precellar-usage/templates/10x_rna_v3.yaml"
)

data = precellar.examples.txg_rna_v3()
assay.add_illumina_reads("rna")
assay.update_read("rna-R1", fastq=data["R1"])
assay.update_read("rna-R2", fastq=data["R2"])

rna_qc = (
    precellar.FastqPipeline(assay, modality="rna")
    .align_with(
        precellar.aligners.Star("/path/to/STAR_index"),
        num_threads=8,
    )
    .run_sink(precellar.sinks.GeneQuantificationSink("gene_matrix.h5ad"))
)
print(rna_qc)
```

### 10x scATAC-seq

```python
import precellar

assay = precellar.Assay(
    "https://raw.githubusercontent.com/regulatory-genomics/precellar/refs/heads/main/skills/precellar-usage/templates/10x_atac.yaml"
)

data = precellar.examples.txg_atac()
assay.add_illumina_reads("atac", forward_strand_workflow=True)
assay.update_read("atac-I2", fastq=data["I2"])
assay.update_read("atac-R1", fastq=data["R1"])
assay.update_read("atac-R2", fastq=data["R2"])

atac_qc = (
    precellar.FastqPipeline(assay, modality="atac")
    .align_with(
        precellar.aligners.BwaMem2("/path/to/BWA_MEM2_index"),
        num_threads=8,
    )
    .run_sink(precellar.sinks.FragmentsSink("fragments.tsv.zst"))
)
print(atac_qc)
```

## RNA end evidence staging

`ScRnaUcfSink(output, storage="v2", alignments="primary", end_evidence=True,
end_staging="disk", end_memory_mb=512, end_format="v2", end_window=32)` saves
the paired raw windows, base qualities and rejection stream. End capture stays
off unless requested. Select the scratch volume with `align_with(..., temp_dir=...)`.

* `disk` builds private sorted runs. Each checksummed Zstd frame carries both
  bitcode rows and the associated fragment observations. Run cursors advance
  sequentially, with a descriptor-aware merge fan-in of at most 32 and extra
  passes as needed. Equal layout keys use the original classified row order.
* `memory` keeps the sortable rows and windows in RAM. It fails explicitly at
  the batch limit, with no swap-to-disk fallback. Use disk for large jobs.
* `end_memory_mb` is a sorting budget in MiB (minimum 64). Half is reserved for
  batch entries, charged using vector capacities plus a spare pair per record.
  The balance allows for merge cursors and frame encoding. A single sortable
  observation must fit the 512 KiB staging frame. STAR, upstream chunks,
  dictionary and writer allocations, file metadata and allocator overhead are
  outside this estimate. This is not an RSS limit. The QC `end_sort` object
  reports batch charges, run counts, intermediate passes and scratch bytes.
* `end_format="v3"` opts into RNAENDS3. Keep `v2` for older consumers. The
  main alignment storage layout stays v2. Regenerate the revision and register
  the matching pair together; equal-key order can differ from older releases.

### Tuning and reading the end-sort counters

`align_with(chunk_size=...)` budgets sequenced bases per thread. For example,
24 threads and 384000 bases give about 30720 PE150 pairs per input batch.
This is separate from the sort run and evidence page limits. The aligner
splits each batch into tasks of 32–1024 records (a tail may be shorter).
Window construction operates on up to 8192 classified records at a time.
Sorting, window construction and scratch compression share the alignment pool.
Intermediate merges move the packed observation alongside the alignment and
only unpack it on final consumption. The last pass reuses runs that already
fit the fan-in. Up to four additional V3 encoder threads compress independent
pages, with a single writer committing them in submission order. The encoder
queues and output pages count toward process RSS outside the sort batch.

`qc["sc_rna_ucf"]["end_sort"]` reports `prepare_s` through opening the final
merge cursors and `final_s` through publishing the paired output. `spill_s`,
`intermediate_s` and `alignment_wait_s` are components of `prepare_s`.
`alignment_wait_s` measures time waiting for input, including the producer's
FASTQ work. Producer timing overlaps consumer work. `intermediate_rows` counts
rewritten rows across passes; `encoders=1` denotes synchronous writing.
