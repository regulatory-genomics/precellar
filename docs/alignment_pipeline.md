# Alignment Pipeline API

`precellar` uses a chainable, lazy pipeline architecture to turn raw single-cell or spatial sequencing reads into aligned BAM files, deduplicated ATAC fragments, or gene count matrices (`.h5ad`):

```text
Assay (seqspec) ─▶ FastqPipeline (lazy config) ─▶ .align_with(Aligner) ─▶ AlignmentJob (one-shot) ─▶ .run_sink(Sink) ─▶ QC dict
```

No FASTQ files are opened until you call `FastqPipeline.preview()` or `AlignmentJob.run_sink(sink)`.

---

## 1. Preparing an `Assay`

An `Assay` describes the library structure and sequencing reads using the `seqspec` 0.3.0 specification (see [seqspec Guide](seqspec-guide.md) and templates under [`skills/precellar-usage/templates/`](../skills/precellar-usage/templates/)).

```python
import precellar

# Load from a local YAML file or an HTTP(S) URL
assay = precellar.Assay("path/to/10x_rna_v3.yaml")

# Update barcode whitelist or region properties
assay.update_region("rna-cell_barcode", onlist="/path/to/whitelist.txt.gz")

# Generate standard Illumina reads (R1/R2/I1/I2) or long reads, then attach FASTQs
assay.add_illumina_reads("rna", length=150)
assay.update_read("rna-R1", fastq="/path/to/R1.fastq.gz")
assay.update_read("rna-R2", fastq="/path/to/R2.fastq.gz")

# Inspect structure and validate before running alignment
print(assay)
report = assay.validate(check_files=True)
assert not report["errors"], report["errors"]
```

### Key `Assay` Methods

| Method | Signature | Description |
| --- | --- | --- |
| `Assay(path)` | `(path)` | Load a `seqspec` YAML from a local path or URL. |
| `validate` | `(*, check_files=False)` | Check structural constraints (and local file existence when `check_files=True`). Returns `{"errors": [...], "warnings": [...]}`. |
| `update_region` | `(region_id, *, min_len=None, max_len=None, sequence=None, sequence_type=None, name=None, onlist=None, reverse_complement=None)` | Update a region's length, fixed sequence, barcode whitelist (`onlist`), or orientation. |
| `add_illumina_reads` | `(modality, *, length=150, forward_strand_workflow=False)` | Replace reads for `modality` with `{modality}-R1/R2/I1/I2`. Set `forward_strand_workflow=True` for forward-strand I2 sequencers (e.g., NovaSeq X, NextSeq 1000/2000). |
| `add_long_reads` | `(modality, *, min_len=100, primer_id=None, read_id=None)` | Replace reads for `modality` with an `unstranded` long read (`max_len=2147483647`). |
| `update_read` | `(read_id=None, *, modality=None, primer_id=None, is_reverse=None, fastq=None, seqarc=None, streams=None, min_len=None, max_len=None, compute_md5=False, infer_read_length=True, infer_read_length_sample=10000)` | Attach FASTQ file(s) (path, list, or glob) or SeqArc archive streams (`seqarc` + `streams`) and optionally override read lengths. |
| `save` / `to_yaml` | `(out)` / `()` | Save the configured assay to YAML (relativizing local paths) or serialize to a string. |

---

## 2. `FastqPipeline`

`FastqPipeline` holds reusable FASTQ slicing, barcode correction, and middleware settings.

```python
pipeline = (
    precellar.FastqPipeline(assay, modality="rna")
    .with_barcode_correction(confidence_threshold=0.9, max_mismatch=1)
    .with_sequencing_type("short-read")   # optional; auto-detected if omitted
    .with_max_reads(20_000)               # optional; useful for quick trial runs
)
```

### Constructor & Modifiers

- **`FastqPipeline(assay, *, modality=None)`**
  - `assay`: a `precellar.Assay`, a path to a YAML file, or a `list` of assays.
  - `modality`: `"rna"`, `"atac"`, `"dna"`, `"spatial"`, etc. Defaults to the first assay's modality if single-modal.
  - **Multi-lane vs. multi-sample**: Passing a list of assays (`FastqPipeline([lane1, lane2])`) or multiple FASTQ files to `update_read(..., fastq=[...])` merges lanes of the **same biological sample**. For **distinct samples** that share a barcode whitelist, instantiate the aligner once and run a separate `FastqPipeline` per sample so barcodes do not collide.
- **`.with_barcode_correction(*, confidence_threshold=0.9, max_mismatch=1)`**
  - Configures probabilistic whitelist barcode correction (`confidence_threshold` in `[0, 1]`).
- **`.with_sequencing_type(sequencing_type)`**
  - Explicitly selects `"short-read"` or `"long-read"`. If omitted, `precellar` infers it from the FASTQ inputs at runtime.
- **`.with_max_reads(max_reads)`**
  - Stops after `max_reads` input records (`> 0`). Recommended for fast trial runs before processing full datasets.
- **`.with_middleware(middleware)`**
  - Attaches a Rust-backed middleware stage (currently `precellar.middleware.tfseq.FloatingBarcodeStage`).

### Alignment-Free Preview

Before loading a genome index or running alignment, you can verify read slicing, adapter matching, and barcode hit rates on a small sample:

```python
preview = pipeline.preview(
    max_reads=2000,
    num_examples=10,
    correct_barcode=True,
    num_threads=4,
)
print(preview["frac_valid_barcode"], preview["fastq"])
for ex in preview["examples"][:3]:
    print(ex)
```

`preview()` returns a `dict` with `num_reads`, `is_long_read`, `is_paired_end`, `frac_valid_barcode`, `num_unique_barcodes`, `top1_barcode_frac`, `top_barcode`, `frac_with_umi`, `fastq`, optional `long_read`, optional middleware metrics, and `examples`. A high `top1_barcode_frac` (e.g., `> 0.2`) or very low `num_unique_barcodes` flags a mis-sliced barcode region (such as accidentally slicing a fixed linker or poly-N stretch), even for whitelist-free assays.

### Attaching an Aligner: `.align_with(...)`

```python
job = pipeline.align_with(
    aligner,
    num_threads=8,
    chunk_size=10_000_000,
    mito_dna=["chrM", "M"],
    temp_dir=None,
)
```

| Parameter | Default | Description |
| --- | --- | --- |
| `aligner` | *(required)* | An instance of `Star`, `BwaMem2`, `MiniBwa`, or `Minimap2`. |
| `num_threads` | `8` | Thread cap shared across FASTQ processing, alignment, and sink execution. |
| `chunk_size` | `10_000_000` | Approximate bases per synchronized FASTQ batch per thread. |
| `mito_dna` | `["chrM", "M"]` | Contig names counted as mitochondrial in alignment and fragment QC. |
| `temp_dir` | `None` | Temporary spill directory used by `FragmentsSink` and `GeneQuantificationSink`. |

Returns a one-shot `AlignmentJob`.

---

## 3. Aligners (`precellar.aligners`)

Instantiate an aligner once and reuse it across multiple `FastqPipeline` runs to avoid reloading the genome index.

| Class | Constructor Signature | Builds Index? | Typical Use |
| --- | --- | --- | --- |
| `Star` | `Star(index_path)` | **No** (requires existing STAR index directory) | Short-read scRNA-seq and Stereo-seq spatial RNA |
| `BwaMem2` | `BwaMem2(index_path, *, fasta=None, build_if_missing=True)` | Yes (from `fasta`) | Short-read scATAC-seq / DNA |
| `MiniBwa` | `MiniBwa(index_prefix, *, fasta=None, build_if_missing=True, num_threads=8, preset=None, methylation=False)` | Yes (from `fasta`) | Fast short-read DNA/ATAC; presets: `'sr'`, `'lr'`, `'adap'` |
| `Minimap2` | `Minimap2(index_path, *, fasta=None, build_if_missing=True, preset='map-ont')` | Yes (from `fasta`) | Long-read RNA (`preset='splice:hq'`) and long-read ATAC/DNA (`preset='map-ont'` / `'map-hifi'`) |

### Additional Aligner Notes

- **`BwaMem2` tuning properties**: `aligner.max_occurrence` (default `500`), `aligner.min_seed_length` (default `19`), and `aligner.set_logging_enabled(bool)`.
- **`Minimap2` presets**:
  - Long-read genomic: `'map-ont'` (default), `'map-pb'`, `'map-hifi'`, `'lr:hq'`
  - Spliced RNA: `'splice'`, `'splice:hq'`, `'splice:sr'`
  - Assembly / short / overlap: `'asm5'`, `'asm10'`, `'asm20'`, `'short'`, `'sr'`, `'ava-pb'`, `'ava-ont'`
  - Note: `index_path` must be the `.mmi` index path (never pass a FASTA path as `index_path`; pass FASTA via `fasta=`).
- **STAR index validation**: Ensure the STAR index directory exists and contains `SA`, `chrName.txt`, and `chrNameLength.txt` before constructing `Star(index_path)`.

---

## 4. Output Sinks (`precellar.sinks`)

Execute an `AlignmentJob` by calling `job.run_sink(sink)` **once**. The producer thread aligns batch *N+1* concurrently while the sink consumes batch *N*.

### `NullSink()`

Discards alignments and returns only FASTQ + alignment QC metrics (useful for alignment benchmarking or dry runs).

### `BamSink(output)`

Writes alignments to a BAM file at `output`.

### `FragmentsSink(output, *, shift_left=4, shift_right=-5, compute_snv=False, compression=None, compression_level=None, dedup_tolerance=None)`

Writes deduplicated ATAC/DNA fragments.

| Parameter | Default | Description |
| --- | --- | --- |
| `output` | *(required)* | Output path (e.g., `"fragments.tsv.gz"` or `"fragments.tsv.zst"`). |
| `shift_left` | `4` | Tn5 shift applied to the left end of paired-end fragments. |
| `shift_right` | `-5` | Tn5 shift applied to the right end of paired-end fragments. |
| `compute_snv` | `False` | Append alignment SNV columns to each fragment line. |
| `compression` | `None` | Explicit compression (`"gzip"`, `"zstd"`, etc.); inferred from `output` suffix when omitted. |
| `compression_level` | `None` | Optional writer compression level. |
| `dedup_tolerance` | `None` | Maximum 5' coordinate distance (bp) for single-end deduplication. Defaults to `5` bp for long-read runs (using clipped alignment 5' coordinates) and `0` bp for short-read runs. |

### `GeneQuantificationSink(...)`

Quantifies UMI-deduplicated gene counts into an `.h5ad` AnnData matrix.

```python
precellar.sinks.GeneQuantificationSink(
    output,
    *,
    strandedness=None,
    transcriptome_index=None,
    gtf=None,
    micro_intron_length=None,
    junction_tolerance=None,
    min_intron_overlap=None,
    layout=None,
)
```

| Parameter | Default | Description |
| --- | --- | --- |
| `output` | *(required)* | Destination `.h5ad` path. |
| `strandedness` | `None` | `"forward"`, `"reverse"`, `"unstranded"`, or `"auto"`. If omitted, uses `assay.chemistry_strandedness` (required for RNA/spatial). |
| `transcriptome_index` | `None` | Path to a STAR index directory providing `geneInfo.tab`, `transcriptInfo.tab`, `exonInfo.tab`, `chrNameLength.txt`, and `chrStart.txt`. Use with non-STAR aligners such as `Minimap2`. Mutually exclusive with `gtf`. |
| `gtf` | `None` | Path to a GTF annotation file (plain, `.gz`, or `.zst`). Works with any aligner. Mutually exclusive with `transcriptome_index`. |
| `micro_intron_length` | `None` (effective: `50`) | Annotated introns `<=` this length are exempted from intron-retention classification. Set `0` for strict behavior. |
| `junction_tolerance` | `None` (effective: `0`) | Allowed base shift between observed splice junctions and annotated exon boundaries. Use `0` for short reads, `4` for PacBio, `6` for ONT. |
| `min_intron_overlap` | `None` (effective: `5`) | Minimum bases extending past a non-terminal exon boundary into an intron to classify as spanning rather than exonic. |
| `layout` | `None` | `precellar.spatial.SpatialLayout.stereo_seq(mask, bin_size=...)` for `modality="spatial"` (see [Spatial Processing](spatial.md)). |

> [!NOTE]
> When supplying `gtf=` or `transcriptome_index=` with a non-STAR aligner, `precellar` validates chromosome names (and lengths for STAR indexes) against the aligner header before processing any reads. Build both indexes from the same reference FASTA and matching GTF (`chr1` vs `1` mismatches fail immediately).

---

## 5. Middleware (`precellar.middleware.tfseq`)

For TFseq floating-barcode extraction before alignment:

```python
floating = precellar.middleware.tfseq.FloatingBarcodeStage(
    output="floating.tsv.gz",
    barcode_table="barcodes.tsv",      # 3 tab-separated columns: name, barcode_1, barcode_2
    flanks=["FLANK1", "FLANK2", "FLANK3"],
    use_read1=False,
    kmer_size=15,
    max_fixed_edit_rate=0.1,
    max_barcode_mismatch=1,
    confidence_threshold=0.9,
    max_expected_errors=None,
    output_num_umis=True,
)
job = precellar.FastqPipeline(assay, modality="rna").with_middleware(floating).align_with(aligner)
```

---

## 6. QC Report Structure

`job.run_sink(sink)` returns a nested Python `dict` that can be serialized directly to JSON:

```python
import json

report = job.run_sink(sink)
with open("qc.json", "w") as fh:
    json.dump(report, fh, indent=2)
```

Top-level keys:

| Key | Present When | Contents |
| --- | --- | --- |
| `funnel` | Always | Unified read/read-pair retention from `input` through `passed_fastq` (and optional `passed_middleware`), `valid_barcode`, `mapped`/`confidently_mapped` (or `properly_paired`), and `transcriptomic`/`unique_umi` or `valid_fragments`/`unique_fragments`, all sharing `input_count` as the common denominator (`frac_of_input`). |
| `fastq` | Always | Total input records, base quality (`frac_q30_bases`), and per-read misformed structure counts (`frac_reads_with_misformed_structure`). |
| `alignment` | Always | Valid barcode fraction (`frac_valid_barcode`), mapping rates (`frac_confidently_mapped`, `frac_properly_paired`, `frac_mitochondrial`), and 100%-normalized stage breakdowns. |
| `gene_quantification` | `GeneQuantificationSink` | Mapping breakdown (`frac_transcriptomic`, `frac_exonic`, `frac_intronic`, `frac_antisense`, `frac_intergenic`, etc.) and UMI quantification stats (`num_unique_umi`, `frac_duplicates`, `frac_spliced`, `frac_unspliced`, `frac_ambiguous`). |
| `fragment` | `FragmentsSink` | Total and unique fragments (`total_fragments`, `num_unique_fragments`), duplication rate (`frac_duplicates`), NFR/mononucleosome fractions, and `size_breakdown` (`nfr`, `mono_nucleosome`, `multi_nucleosome`). |
| `long_read` | Long-read assays | Adapter orientation, composite alignment, barcode extraction, and consensus metrics. |

---

## 7. Complete Recipes

### Short-Read scRNA-seq (STAR)

```python
import precellar

assay = precellar.Assay("skills/precellar-usage/templates/10x_rna_v3.yaml")
assay.add_illumina_reads("rna")
assay.update_read("rna-R1", fastq="R1.fastq.gz")
assay.update_read("rna-R2", fastq="R2.fastq.gz")

qc = (
    precellar.FastqPipeline(assay, modality="rna")
    .align_with(precellar.aligners.Star("/path/to/STAR_index"), num_threads=8)
    .run_sink(precellar.sinks.GeneQuantificationSink("gene_matrix.h5ad"))
)
```

### Long-Read scRNA-seq (Minimap2 + GTF or STAR Index)

```python
import precellar

assay = precellar.Assay("skills/precellar-usage/templates/10x_rna_v3_flt_seq.yaml")
assay.update_region("10x_barcode", onlist="/path/to/3M-february-2018.txt.gz")
assay.update_read("R1", fastq="ont_reads.fastq.gz")

qc = (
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

### Multi-Sample Processing (Reuse Aligner)

```python
import precellar

star = precellar.aligners.Star("/path/to/STAR_index")

for sample_id, (r1, r2) in samples.items():
    assay = precellar.Assay("skills/precellar-usage/templates/10x_rna_v3.yaml")
    assay.add_illumina_reads("rna")
    assay.update_read("rna-R1", fastq=r1)
    assay.update_read("rna-R2", fastq=r2)

    qc = (
        precellar.FastqPipeline(assay, modality="rna")
        .align_with(star, num_threads=8)
        .run_sink(precellar.sinks.GeneQuantificationSink(f"{sample_id}.h5ad"))
    )
```

---

## 8. Common Pitfalls

- **Calling `run_sink` on `FastqPipeline`**: Always call `.align_with(aligner)` first to obtain an `AlignmentJob`.
- **Reusing an `AlignmentJob`**: Each `AlignmentJob` is one-shot; calling `run_sink()` twice raises `RuntimeError`. Create a new job from the reusable `FastqPipeline` instead.
- **Passing sink options to `align_with()`**: `shift_left`, `shift_right`, `strandedness`, `gtf`, and `junction_tolerance` belong on the sink, not `align_with()`.
- **Passing both `gtf=` and `transcriptome_index=`**: They are mutually exclusive. Omit both when aligning with `Star`.
- **Omitting `strandedness` for RNA**: Either set `chemistry_strandedness` in the `seqspec` YAML or pass `strandedness=` to `GeneQuantificationSink`.
