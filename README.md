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
