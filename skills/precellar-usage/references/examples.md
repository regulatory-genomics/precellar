# Protocol Examples & Built-in Test Datasets

All recipes below load templates from `templates/<name>.yaml` inside this skill directory (replace `<skill_dir>` with the installed skill path, or use a raw GitHub URL). Replace reference index paths with your local genome index before running.

`precellar.examples` provides small ~2.5M-read test datasets (auto-downloaded and cached) for verifying protocols end-to-end.

## Protocol-Specific Quirks Summary

| Protocol | Template | Read setup | Special notes |
| --- | --- | --- | --- |
| 10x scRNA-seq v3 | `10x_rna_v3.yaml` | `add_illumina_reads("rna")` → `rna-R1`, `rna-R2` | `chemistry_strandedness: reverse` in template |
| sci-RNA-seq3 | `sci_rna_seq3.yaml` | Pre-defined `R1`, `R2` | Do **not** call `add_illumina_reads` unless regenerating reads |
| MARS-seq | `mars_seq.yaml` | `add_illumina_reads("rna")` → `rna-R1`, `rna-R2` | Set `strandedness` explicitly on `GeneQuantificationSink` |
| MGI DNBelab C4 RNA v1 | `dnbelabc4_rna_v1_dark.yaml` | Pre-defined `R1`, `R2` | Dark-cycle oligo structure already modeled in template |
| 10x scATAC-seq | `10x_atac.yaml` | `add_illumina_reads("atac", forward_strand_workflow=True)` → `atac-I2`, `atac-R1`, `atac-R2` | Check whether the sequencer uses forward-strand I2 (`True` on NovaSeq X / NextSeq 1000/2000; `False` on NovaSeq 6000 / NextSeq 500) |
| MGI DNBelab C4 ATAC v1 | `dnbelabc4_atac_v1.yaml` | Pre-defined `R1`, `R2` | `FragmentsSink` |
| dscATAC-seq | `dscATAC.yaml` | Pre-defined `R1`, `R2` | Multi-part combinatorial barcode + variable phase in R1 |
| scifi-ATAC-seq | `scifi_atac.yaml` | Pre-defined `I2`, `R1`, `R2` | GEM barcode in `I2`, Tn5 tags in `R1`/`R2` |
| 10x Multiome | `10x_rna_atac.yaml` | `add_illumina_reads("rna")` + `add_illumina_reads("atac", forward_strand_workflow=...)` | Run two separate `FastqPipeline` passes (`modality="rna"` and `modality="atac"`) |
| SHARE-seq | `share_seq.yaml` | Pre-defined `rna-I1/R1/R2`, `atac-I1/R1/R2` | If `rna-R2` is trimmed to 10 bp UMI, pass `min_len=10, max_len=10` to `update_read("rna-R2", ...)` |
| SNARE-seq | `snare_seq.yaml` | Pre-defined `rna-R1/R2`, `atac-I1/R1/R2` | Separate RNA and ATAC pipeline passes |
| Droplet Paired-Tag | `droplet_paired_tag.yaml` | `add_illumina_reads("rna")` + `add_illumina_reads("atac")` | Separate RNA and ATAC pipeline passes |

## Gene Expression (Short-Read)

### 10x scRNA-seq v3

```python
import precellar

assay = precellar.Assay("<skill_dir>/templates/10x_rna_v3.yaml")
data = precellar.examples.txg_rna_v3()

assay.add_illumina_reads("rna")
assay.update_read("rna-R1", fastq=data["R1"])
assay.update_read("rna-R2", fastq=data["R2"])

rna_qc = (
    precellar.FastqPipeline(assay, modality="rna")
    .align_with(precellar.aligners.Star("/path/to/STAR_index"), num_threads=8)
    .run_sink(precellar.sinks.GeneQuantificationSink("gene_matrix.h5ad"))
)
```

### sci-RNA-seq3 (pre-defined reads)

```python
import precellar

assay = precellar.Assay("<skill_dir>/templates/sci_rna_seq3.yaml")
data = precellar.examples.sci_rna_seq3()

assay.update_read("R1", fastq=data["R1"])
assay.update_read("R2", fastq=data["R2"])

rna_qc = (
    precellar.FastqPipeline(assay, modality="rna")
    .align_with(precellar.aligners.Star("/path/to/STAR_index"), num_threads=8)
    .run_sink(
        precellar.sinks.GeneQuantificationSink("gene_matrix.h5ad", strandedness="forward")
    )
)
```

## Gene Expression (Long-Read Minimap2)

When quantifying RNA alignments from a non-STAR aligner such as `Minimap2`, supply transcript annotation via either `gtf=` or `transcriptome_index=` (a STAR index directory built from the same FASTA). Set `junction_tolerance=6` for ONT or `4` for PacBio:

```python
import precellar

assay = precellar.Assay("<skill_dir>/templates/10x_rna_v3_flt_seq.yaml")
assay.update_region("rna-cell_barcode", onlist="/path/to/3M-february-2018.txt.gz")
assay.update_read("R1", fastq="/path/to/ont_reads.fastq.gz")

rna_qc = (
    precellar.FastqPipeline(assay, modality="rna")
    .with_sequencing_type("long-read")
    .align_with(
        precellar.aligners.Minimap2(
            "/path/to/GRCh38.splice_hq.mmi",
            preset="splice:hq",
            build_if_missing=False,
        ),
        num_threads=8,
    )
    .run_sink(
        precellar.sinks.GeneQuantificationSink(
            "gene_matrix.h5ad",
            strandedness="unstranded",
            gtf="/path/to/genes.gtf.gz",  # or transcriptome_index="/path/to/STAR_index"
            junction_tolerance=6,
        )
    )
)
```

## Chromatin Accessibility (ATAC)

### 10x scATAC-seq

```python
import precellar

assay = precellar.Assay("<skill_dir>/templates/10x_atac.yaml")
data = precellar.examples.txg_atac()

assay.add_illumina_reads("atac", forward_strand_workflow=True)
assay.update_read("atac-I2", fastq=data["I2"])
assay.update_read("atac-R1", fastq=data["R1"])
assay.update_read("atac-R2", fastq=data["R2"])

atac_qc = (
    precellar.FastqPipeline(assay, modality="atac")
    .align_with(precellar.aligners.BwaMem2("/path/to/BWA_MEM2_index"), num_threads=8)
    .run_sink(precellar.sinks.FragmentsSink("fragments.tsv.zst"))
)
```

## Multi-Omics

### 10x Multiome (RNA + ATAC)

```python
import precellar

assay = precellar.Assay("<skill_dir>/templates/10x_rna_atac.yaml")
data = precellar.examples.txg_multiome()

assay.add_illumina_reads("rna")
assay.update_read("rna-R1", fastq=data["rna-R1"])
assay.update_read("rna-R2", fastq=data["rna-R2"])

assay.add_illumina_reads("atac", forward_strand_workflow=True)
assay.update_read("atac-I2", fastq=data["atac-I2"])
assay.update_read("atac-R1", fastq=data["atac-R1"])
assay.update_read("atac-R2", fastq=data["atac-R2"])

rna_qc = (
    precellar.FastqPipeline(assay, modality="rna")
    .align_with(precellar.aligners.Star("/path/to/STAR_index"), num_threads=8)
    .run_sink(precellar.sinks.GeneQuantificationSink("gene_matrix.h5ad"))
)

atac_qc = (
    precellar.FastqPipeline(assay, modality="atac")
    .align_with(precellar.aligners.BwaMem2("/path/to/BWA_MEM2_index"), num_threads=8)
    .run_sink(precellar.sinks.FragmentsSink("fragments.tsv.zst"))
)
```

### SHARE-seq (override `rna-R2` length when trimmed to UMI)

```python
import precellar

assay = precellar.Assay("<skill_dir>/templates/share_seq.yaml")
data = precellar.examples.share_seq()

assay.update_read("rna-I1", fastq=data["rna-I1"])
assay.update_read("rna-R1", fastq=data["rna-R1"])
assay.update_read("rna-R2", fastq=data["rna-R2"], min_len=10, max_len=10)

assay.update_read("atac-I1", fastq=data["atac-I1"])
assay.update_read("atac-R1", fastq=data["atac-R1"])
assay.update_read("atac-R2", fastq=data["atac-R2"])
```

## Built-in Example Dataset Loaders (`precellar.examples`)

- RNA: `txg_rna_v3()`, `sci_rna_seq3()`, `mars_seq()`, `dnbelabc4_rna_v1()`
- ATAC: `txg_atac()`, `dnbelabc4_atac_v1()`, `dsc_atac()`, `scifi_atac()`
- Multi-omics: `txg_multiome()`, `share_seq()`, `snare_seq()`, `droplet_paired_tag()`
