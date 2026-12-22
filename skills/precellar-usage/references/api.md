# precellar Python API Reference

All signatures below match the Rust `#[pyo3(...)]` definitions in `precellar`.

## Standard 4-Stage Pipeline

```python
import json
import precellar

assay = precellar.Assay.from_template("10x_rna_v3")
assay.update_region("rna-cell_barcode", onlist="/path/to/whitelist.txt.gz")
assay.add_illumina_reads("rna", length=150)
assay.update_read("rna-R1", fastq="/path/to/R1.fastq.gz")
assay.update_read("rna-R2", fastq="/path/to/R2.fastq.gz")

check = assay.validate(check_files=True)
assert not check["errors"], check["errors"]

job = (
    precellar.FastqPipeline(assay, modality="rna")              # 1. assay + modality
    .with_barcode_correction(confidence_threshold=0.9, max_mismatch=1)
    .with_max_reads(20_000)                                     # 2. optional modifiers (omit for full run)
    .align_with(                                                # 3. aligner -> AlignmentJob
        precellar.aligners.Star("/path/to/star_index"),
        num_threads=8,
        chunk_size=10_000_000,
    )
)
report = job.run_sink(                                          # 4. single terminal sink
    precellar.sinks.GeneQuantificationSink("matrix.h5ad", strandedness="reverse")
)

with open("qc.json", "w") as fh:
    json.dump(report, fh, indent=2)
```

## Anti-Patterns (Forbidden)

| Forbidden | Failure | Do instead |
| --- | --- | --- |
| `FastqPipeline(...).run_sink(sink)` | `AttributeError` (`run_sink` is on `AlignmentJob`) | Call `.align_with(aligner)` first |
| `FastqPipeline(assay, aligner, ...)` | `TypeError` | Attach aligner via `.align_with(aligner)` |
| `job.run_sink("out.h5ad")` | `TypeError` | Pass a sink object (`GeneQuantificationSink(...)`, etc.) |
| Calling `run_sink` twice on one `job` | `RuntimeError: already been consumed` | Build a new job from `FastqPipeline` |
| `align_with(..., shift_left=4)` or `strandedness=...` | `TypeError` | Pass to `FragmentsSink` / `GeneQuantificationSink` |
| Passing both `gtf=` and `transcriptome_index=` | `RuntimeError` (mutually exclusive) | Provide at most one annotation source |
| RNA `GeneQuantificationSink` with no `strandedness` and no `chemistry_strandedness` | `RuntimeError` | Set `chemistry_strandedness` or pass `strandedness=` |
| `with_sequencing_type("nanopore")` | `ValueError` | Use `"short-read"` or `"long-read"` |
| `Star("/invalid/dir")` | Rust panic | Verify index files (`SA`, `chrName.txt`) exist before calling |
| `Minimap2("idx.mmi")` with `build_if_missing=True` and no `fasta=` | `ValueError` | Pass `fasta=` or an existing `.mmi` index |

## Templates & `precellar.Assay`

```python
precellar.list_templates()             # -> list[str] of built-in template names
assay = precellar.Assay.from_template("10x_rna_v3")
assay = precellar.Assay("assay.yaml")  # local path or URL
```

| Method | Signature | Notes |
| --- | --- | --- |
| `from_template` | `(name)` (classmethod) | Load built-in template (with or without `.yaml`). |
| `validate` | `(*, check_files=False)` | Returns `{"errors": [...], "warnings": [...]}` without opening FASTQs. |
| `update_region` | `(region_id, *, min_len=None, max_len=None, sequence=None, sequence_type=None, name=None, onlist=None, reverse_complement=None)` | Updates region metadata/whitelist. Setting `onlist=` auto-populates required `Onlist` fields; passing `onlist=None` leaves any existing `onlist` unchanged (author custom YAML when creating a whitelist-free assay such as Drop-seq or CEL-Seq2). Setting `sequence=` on a `fixed` region syncs `min_len`/`max_len` unless given. |
| `add_illumina_reads` | `(modality, *, length=150, forward_strand_workflow=False)` | Removes prior reads for `modality`, adds `{modality}-R1/R2/I1/I2`. Use `forward_strand_workflow=True` for forward-strand I2 sequencers (e.g. NovaSeq X, NextSeq 1000/2000). Unattached index reads (e.g. `rna-I1`) are safely ignored when not needed. |
| `add_long_reads` | `(modality, *, min_len=100, primer_id=None, read_id=None)` | Removes prior reads for `modality`, adds an `unstranded` long read (`max_len=2147483647`). Default `read_id` is `{modality}-R1`. |
| `update_read` | `(read_id=None, *, modality=None, primer_id=None, is_reverse=None, fastq=None, seqarc=None, streams=None, min_len=None, max_len=None, compute_md5=False, infer_read_length=True, infer_read_length_sample=10000)` | Creates or updates a read. `fastq` accepts a path, list, or glob. `seqarc` requires `streams` (mutually exclusive with `fastq`). |
| `delete_read` / `delete_region` | `(id)` | Remove a read or region. |
| `modalities` | `()` | Returns `list[str]`. |
| `whitelist` | `(modality)` | Returns combined barcode whitelist `list[str]` if configured. |
| `to_yaml` / `save` | `()` / `(out)` | Serialize to YAML string or file (converting local paths relative to `out`). |
| `__repr__` | | ASCII tree showing `region_id(min-max)` and `[↓R1(150)✓]` read markers (`↓` pos, `↑` neg, `✓`/`✗` files attached). |

Properties on `Assay`: `id`, `name`, `description`, `doi`, `chemistry_strandedness`, `sequence_protocol`, `sequence_kit`, `filename`.

## Aligners (`precellar.aligners`)

| Class | Signature | Builds index? |
| --- | --- | --- |
| `Star` | `(index_path)` | **No.** Requires an existing STAR index directory. |
| `BwaMem2` | `(index_path, *, fasta=None, build_if_missing=True)` | Yes, from `fasta`. |
| `MiniBwa` | `(index_prefix, *, fasta=None, build_if_missing=True, num_threads=8, preset=None, methylation=False)` | Yes, from `fasta`. |
| `Minimap2` | `(index_path, *, fasta=None, build_if_missing=True, preset='map-ont')` | Yes, from `fasta` (required when building). |

Common `Minimap2` presets: `splice:hq` (long-read RNA), `map-ont` / `map-hifi` (long-read DNA/ATAC).

## Sinks (`precellar.sinks`)

| Class | Signature | Output |
| --- | --- | --- |
| `NullSink` | `()` | None (QC only) |
| `BamSink` | `(output)` | BAM file |
| `FragmentsSink` | `(output, *, shift_left=4, shift_right=-5, compute_snv=False, compression=None, compression_level=None)` | Deduplicated fragments TSV |
| `GeneQuantificationSink` | `(output, *, strandedness=None, transcriptome_index=None, gtf=None, micro_intron_length=None, junction_tolerance=None)` | `.h5ad` gene count matrix |

For `GeneQuantificationSink`: `gtf` and `transcriptome_index` are mutually exclusive. Omit both when using STAR (which embeds annotation in its index). For long-read RNA, set `junction_tolerance=4` (PacBio) or `6` (ONT).

## Pipeline (`precellar.FastqPipeline` → `precellar.AlignmentJob`)

| Method | Signature |
| --- | --- |
| `FastqPipeline` | `(assay, *, modality=None)` |
| `.with_barcode_correction` | `(*, confidence_threshold=0.9, max_mismatch=1)` |
| `.with_sequencing_type` | `(sequencing_type)` — `"short-read"` or `"long-read"` |
| `.with_max_reads` | `(max_reads)` — cap records processed (great for trial runs) |
| `.preview` | `(*, max_reads=2000, num_examples=10, correct_barcode=True, num_threads=4)` → `dict` (alignment-free slicing, barcode hit rate, QC, and sample slices) |
| `.with_middleware` | `(middleware)` — `precellar.middleware.tfseq.FloatingBarcodeStage` |
| `.with_read_name_barcode` | `(pattern, *, read_id=None, barcode_order=None)` |
| `.align_with` | `(aligner, *, num_threads=8, chunk_size=10000000, mito_dna=["chrM", "M"], temp_dir=None)` → `AlignmentJob` |
| `AlignmentJob.run_sink` | `(sink)` → `dict` (QC report) |

**Multi-sample vs. multi-lane**: Pass a list/glob to `update_read(..., fastq=[...])` or `FastqPipeline([assay_lane1, assay_lane2])` only to merge multiple lanes of the **same** sample. For **distinct biological samples** sharing a barcode whitelist, instantiate the aligner once (to avoid reloading the genome index) and run a separate `FastqPipeline(assay_i)` per sample to prevent barcode collisions.

## Utilities (`precellar.utils`)

- `inspect_fastq(in_fq, *, max_reads=2000, mode='auto', end_window=250, consensus_threshold=0.8, kmer_size=12, input_compression=None)` — samples up to `max_reads` records and returns length statistics plus mode-specific structural clues (`consensus`/`fixed_runs`/`adapter_hits` for short-read; 5'/3' `adapter_hits`/`enriched_kmers`/`poly_tail` for long-read). `mode='auto'` uses the 500 bp average-length threshold.
- `trim_fastq(in_fq, out_fq, length, ...)` — truncates each read to `length` bases (does **not** limit record count; use `FastqPipeline.with_max_reads(n)` for trial runs).
- `strip_barcode_from_fastq(in_fq, out_fq, *, regex, out_barcode, from_description=False, ...)`
- `extract_barcode_from_name(in_fq, *, out_fq=None, rename=None, get_barcode=None, barcode_fq=None, ...)`
- `multiplex_fastq(input_read1, output_read1, output_barcode, *, input_read2=None, output_read2=None, ...)`
- `bam_to_fastq(input, output_dir, *, compression_level=None)`
