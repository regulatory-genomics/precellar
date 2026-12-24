---
name: precellar-usage
description: Guide users through identifying single-cell library structures, authoring and validating precellar seqspec YAML files, generating runnable precellar preprocessing scripts with trial runs, and diagnosing QC reports.
---

# precellar Usage Skill

Use this skill when the user wants to configure a sequencing assay for `precellar`, write or fix a `seqspec` YAML, write a preprocessing Python script, or diagnose `precellar` QC output.

## References

Load only what you need for the current step:

- `templates/` — ready-to-use `seqspec` YAML templates for 23 common single-cell and spatial protocols.
- `references/templates-index.md` — index of `templates/` and standard primer/adapter sequences.
- `references/seqspec-guide.md` — complete `seqspec` 0.3.0 specification and validation rules.
- `references/api.md` — verified `precellar` Python API, complete recipes, and anti-patterns.
- `references/examples.md` — protocol-specific runnable recipes (RNA, ATAC, multi-omics, long-read) and `precellar.examples` datasets.
- `references/log-diagnostics.md` — QC JSON field definitions, thresholds, and troubleshooting.

## Workflow

Follow these four stages in order. Never skip confirmation of the library layout before running alignment.

### 1. Identify Library Structure & Gather Requirements

1. Read the user's description (or library diagram image) and check `references/templates-index.md` (and the YAML files in `templates/`) for the closest template.
2. When the library structure or read lengths are uncertain and FASTQ files are available, inspect a small sample first:

```python
import precellar
info = precellar.utils.inspect_fastq("/path/to/R1.fastq.gz", max_reads=2000)
```

   - In `"short-read"` mode (average length <= 500 bp), inspect `length`, `consensus`, `fixed_runs`, and `adapter_hits` to locate fixed linkers, poly-T stretches, and barcode/UMI spans.
   - In `"long-read"` mode (average length > 500 bp), inspect 5'/3' `adapter_hits` (hit rate, strand balance, and offset from read end), `enriched_kmers` (for custom linkers), and `poly_tail` to determine orientation and whether upstream trimming already removed adapters.
3. If working from an image:
   - First summarize the 5'→3' region order in plain text (e.g., `P5 -> TruSeqR1 -> BC(16) -> UMI(12) -> polyT -> cDNA -> TruSeqR2 -> P7`) and ask the user to confirm.
   - Look up named primers/adapters (`TruSeqR1`, `NexteraR1`, `ME1`, `TSO`, etc.) in `references/templates-index.md` rather than transcribing bases by eye.
4. Ask for any missing essentials before writing files:
   - **Desired output**: gene count matrix (`.h5ad`), ATAC fragments (`.tsv.gz`), or BAM.
   - **Modality & platform**: short-read Illumina vs long-read ONT/PacBio; single-modal vs multi-modal.
   - **RNA `chemistry_strandedness`**: `forward`, `reverse` (most 10x), or `unstranded`. Explain briefly if the user is unsure.
   - **Barcode whitelist**: local path (or confirm using the template's remote URL). Required for long-read assays.
   - **Barcode / UMI lengths**: confirm whether fixed or variable.
   - **Read length & FASTQ / SeqArc paths** (and for Illumina I2 assays, whether forward-strand workflow applies).
   - **Reference & aligner**: STAR requires an existing index directory; BwaMem2 / MiniBwa / Minimap2 can build from FASTA.
   - **Output directory**: write artifacts only to user-specified paths.

### 2. Author & Validate the seqspec YAML

Prefer starting from a template in `templates/` and modifying it via the Python API over hand-editing raw YAML:

```python
import precellar

assay = precellar.Assay("<skill_dir>/templates/10x_rna_v3.yaml")
assay.update_region("rna-cell_barcode", onlist="/path/to/whitelist.txt.gz")
assay.add_illumina_reads("rna", length=150)  # or assay.add_long_reads("atac", min_len=100)
assay.update_read("rna-R1", fastq="/path/to/R1.fastq.gz")
assay.update_read("rna-R2", fastq="/path/to/R2.fastq.gz")
```

- When no template in `templates/` fits, author a YAML following `references/seqspec-guide.md` and load it with `precellar.Assay(path)`.
- Always validate before proceeding, and when FASTQ files are attached, run an alignment-free preview to verify slicing and barcode extraction before building any genome alignment job:

```python
report = assay.validate(check_files=True)
assert not report["errors"], report["errors"]
print(assay)  # show the ASCII layout tree to the user

preview = precellar.FastqPipeline(assay, modality="rna").preview(max_reads=2000)
# Check preview["fastq"], preview["frac_valid_barcode"], and preview["examples"]
assay.save("/user/out/assay.yaml")
```

- Show the `print(assay)` tree (and any `report["warnings"]`) to the user to confirm region order, lengths, read directions (`↓` pos / `↑` neg), and attached files (`✓`).

### 3. Generate Preprocessing Script & Run a Trial

Write a clean, self-contained Python script using `references/api.md`. Always follow the 4-stage pipeline shape:

```python
job = (
    precellar.FastqPipeline(assay, modality="rna")
    .with_barcode_correction(confidence_threshold=0.9, max_mismatch=1)
    .with_max_reads(20_000)  # remove or expose via --max-reads for full run
    .align_with(precellar.aligners.Star("/path/to/star_index"), num_threads=8)
)
report = job.run_sink(
    precellar.sinks.GeneQuantificationSink("matrix.h5ad", strandedness="reverse")
)
```

- Support a `--max-reads` CLI flag so the exact same script runs both a small trial (e.g. `20_000` reads into a `_trial/` subdirectory) and the full dataset.
- Always write `report` to `qc.json` and print a summary.
- Before constructing `Star(index_path)`, verify the directory contains STAR index files (`SA`, `chrName.txt`, etc.) so it does not panic.

### 4. Inspect QC & Report Anomalies

Read `qc.json` and check against `references/log-diagnostics.md`:

- **Structure / slicing**: `fastq.frac_reads_with_misformed_structure` (should be absent or near `0`), `fastq.frac_q30_bases`.
- **Barcodes & alignment**: `alignment.frac_valid_barcode` (`< 0.5` usually means wrong barcode offset, length, `reverse_complement`, or whitelist), `alignment.frac_confidently_mapped`, `alignment.frac_properly_paired`.
- **RNA quantification**: `gene_quantification.mapping.frac_antisense` (`> 0.5` means `chemistry_strandedness` is flipped), `frac_transcriptomic`, `frac_intronic`, `quantification.frac_duplicates`.
- **ATAC fragments**: `fragment.num_unique_fragments`, `frac_duplicates`, `frac_fragment_in_nucleosome_free_region`.
- **Long-read**: `long_read` orientation, composite alignment, barcode extraction, and consensus metrics.

Consider biological context before flagging an anomaly (e.g., elevated `frac_intronic` is normal for snRNA-seq; elevated `frac_mitochondrial` can be normal in ATAC). If a configuration error is detected, explain the root cause, fix the seqspec or script, and re-run the trial.

## Hard Rules

- Never call `run_sink` on `FastqPipeline`; always call `.align_with(aligner)` first.
- Never call `run_sink` twice on the same `AlignmentJob`, and never pass a path string instead of a Sink object.
- Never pass both `gtf=` and `transcriptome_index=` to `GeneQuantificationSink`.
- Never pass `shift_left`, `shift_right`, or `strandedness` to `align_with()`; they belong on the sink.
- Never omit `chemistry_strandedness` / `strandedness=` for RNA gene quantification.
- Remember `add_illumina_reads()` prefixes read IDs with the modality (`rna-R1`, `atac-R2`, ...) and deletes prior reads of that modality.
- For long-read assays, `library_spec` must describe what is actually present in the FASTQ (omit adapters already trimmed upstream), every barcoded end needs >= 12 bp of `fixed` anchor sequence, and every barcode needs an `onlist`.
