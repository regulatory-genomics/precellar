# QC & Log Diagnostics

`AlignmentJob.run_sink(sink)` returns a Python `dict` containing the structured QC report. Always persist it to disk in your preprocessing script:

```python
import json
report = job.run_sink(sink)
with open("qc.json", "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))
```

The keys below correspond directly to `precellar-core/src/qc.rs`.

## Top-Level Sections

| Key | Present When |
| --- | --- |
| `funnel` | Always (unified retention table with `input_count` as common denominator) |
| `fastq` | Always |
| `alignment` | Always |
| `gene_quantification` | `GeneQuantificationSink` is used |
| `fragment` | `FragmentsSink` is used |
| `long_read` | Long-read assay |
| `<middleware>` | `with_middleware(...)` is used (e.g., `tfseq`) |

## `funnel` — Unified Read-Retention Funnel

Every stage shares the same denominator (`input_count`, in `reads` for single-end/long-read or `read_pairs` for paired-end), showing both cumulative retention (`frac_of_input`) and step-to-step retention (`frac_of_prev`):

```json
{
  "unit": "reads",
  "input_count": 100000,
  "stages": [
    {"stage": "input",              "count": 100000, "frac_of_input": 1.000, "frac_of_prev": 1.000},
    {"stage": "passed_fastq",       "count":  98500, "frac_of_input": 0.985, "frac_of_prev": 0.985},
    {"stage": "valid_barcode",      "count":  91000, "frac_of_input": 0.910, "frac_of_prev": 0.924},
    {"stage": "mapped",             "count":  86000, "frac_of_input": 0.860, "frac_of_prev": 0.945},
    {"stage": "transcriptomic",     "count":  68000, "frac_of_input": 0.680, "frac_of_prev": 0.791},
    {"stage": "unique_umi",         "count":  39000, "frac_of_input": 0.390, "frac_of_prev": 0.574}
  ]
}
```

Start triage by locating the stage with the largest drop in `frac_of_prev`, then inspect that stage's detailed breakdown below.

## `fastq` — Read Slicing & Base Quality

```json
{
  "input_records": 100000,
  "passed_records": 99500,
  "frac_passed": 0.995,
  "frac_reads_with_misformed_structure": {"R1": 0.0, "R2": 0.0},
  "frac_q30_bases": {"umi": 0.93, "barcode": 0.95, "read1": 0.94, "read2": 0.90}
}
```

- Keys in `frac_reads_with_misformed_structure` are `read_id` values (`R1`, `R2`, `I1`, ...) and appear only when the fraction is `> 0`. Absence of a read key means all reads matched the seqspec structure.
- Keys in `frac_q30_bases` are segment names: `umi`, `barcode`, `read1`, `read2`.

| Symptom | Likely Cause | Fix |
| --- | --- | --- |
| `frac_reads_with_misformed_structure.<R1> > 0.5` | Fixed sequence mismatch, wrong region lengths/order, or swapped barcode/UMI | Verify fixed sequences against `templates-index.md` and check `print(assay)` 5'→3' layout |
| All reads misformed despite correct fixed sequences | Read strand mismatch (e.g., R2 assigned as R1) | Check `primer_id` and `strand` (`neg` for R2) |
| `frac_q30_bases.umi` or `.barcode` much lower than read1/read2 | Offset shifted into low-quality bases or linker | Verify barcode/UMI start positions and lengths |
| Index read (e.g., `I1`) appears in `frac_reads_with_misformed_structure` | Index read length disagrees with `min_len`/`max_len` | Update `min_len`/`max_len` via `update_read()` |

## `alignment`

```json
{
  "sequenced_reads": 100000,
  "sequenced_read_pairs": 50000,
  "frac_properly_paired": 0.97,
  "frac_confidently_mapped": 0.88,
  "frac_unmapped": 0.05,
  "frac_valid_barcode": 0.92,
  "frac_mitochondrial": 0.04,
  "mapping_breakdown": {
    "total": 92000,
    "uniquely_mapped_high_qual": 0.88,
    "uniquely_mapped_low_qual": 0.03,
    "multimapped": 0.04,
    "unmapped": 0.05
  }
}
```

`mapping_breakdown` partitions all valid-barcode reads (`total`) into four mutually exclusive categories that sum to `1.0`.

Definitions:
- `frac_valid_barcode` = reads with a valid barcode / total reads.
- `frac_unmapped` = 1 - mapped / reads with a valid barcode.
- `frac_confidently_mapped` = uniquely mapped reads with MQ >= 30 / reads with a valid barcode.
- `frac_properly_paired` = properly paired reads / total read pairs.

| Symptom | Likely Cause | Fix |
| --- | --- | --- |
| `frac_valid_barcode < 0.5` | Wrong barcode position/length, wrong `reverse_complement` / `forward_strand_workflow` (ATAC I2), or mismatched whitelist | Verify `sequence_type: onlist`, `onlist.url`, `min_len == max_len`, `reverse_complement`, and Illumina I2 `forward_strand_workflow` |
| `preview.top1_barcode_frac > 0.2` or collapsed `num_unique_barcodes` | Barcode region accidentally slices a fixed linker, adapter, or homopolymer (especially noticeable on whitelist-free assays) | Check `preview["top_barcode"]` and `preview["examples"]` to fix barcode start offset/length |
| `frac_valid_barcode == 0.0` | Missing `region_type: barcode` or missing/unreadable `onlist` | Check `assay.validate(check_files=True)` and `assay.whitelist(modality)` |
| `frac_confidently_mapped < 0.5` | Wrong species/genome build, contamination, or untrimmed adapters | Check reference genome and inspect sink metrics |
| `frac_unmapped > 0.5` with normal `frac_valid_barcode` | Wrong reference or reversed R2 read orientation | Check R2 `strand` and reference genome |
| `frac_properly_paired < 0.8` (paired-end only, `sequenced_read_pairs > 0`) | Swapped R1/R2 `strand` or `primer_id` (note: `0.0` is expected for single-target 3' RNA where only R2 aligns to the genome) | Compare `sequence_spec` against template |
| Unexpected `sequenced_reads` | Wrong FASTQ path or overly broad glob | Inspect `assay.to_yaml()` `files` entries |
| `frac_mitochondrial > 0.3` (RNA) | Sample quality or library bias (not necessarily a config bug) | Confirm `frac_confidently_mapped` first; report to user |

## `gene_quantification` — RNA Count Matrix

```json
{
  "total_reads": 92000,
  "num_transcriptomic": 66240,
  "frac_transcriptomic": 0.72,
  "mapping": {
    "frac_intronic": 0.12, "frac_exonic": 0.60, "frac_spanning": 0.08,
    "frac_mixed": 0.05, "frac_intergenic": 0.10, "frac_multimapped": 0.03,
    "frac_discordant": 0.01, "frac_antisense": 0.01, "frac_unassigned": 0.00
  },
  "quantification": {
    "num_unique_umi": 1200000, "frac_duplicates": 0.42,
    "frac_spliced": 0.78, "frac_unspliced": 0.15, "frac_ambiguous": 0.07
  }
}
```

| Symptom | Likely Cause | Fix |
| --- | --- | --- |
| `mapping.frac_antisense > 0.5` | Flipped `chemistry_strandedness` or sink `strandedness=` | Swap `forward` <-> `reverse` and re-run |
| High `frac_intergenic`, low `frac_exonic` and `frac_antisense` | GTF/annotation does not match genome FASTA/index | Use matching GTF or transcriptome index |
| `frac_transcriptomic < 0.3` with normal `frac_confidently_mapped` | Missing genes in annotation or low mRNA fraction | Verify `gtf=` / `transcriptome_index=` (mutually exclusive) |
| High `frac_intronic` (> 0.5) | Normal for snRNA-seq; otherwise possible gDNA contamination or mis-sliced cDNA | Check `frac_antisense` and confirm whether sample is nuclei |
| `quantification.frac_duplicates > 0.9` | Wrong UMI position or too-short UMI length | Check `umi` `min_len`/`max_len` (e.g., 12 bp for 10x v3) |
| `num_unique_umi` near 0 | Empty barcode/UMI slices or reads filtered out | Check `fastq.frac_reads_with_misformed_structure` |
| Very low `frac_spliced` + very high `frac_unspliced` | Nuclei sample or overly small `micro_intron_length` | Consider adjusting `micro_intron_length` (default 50) |

## `fragment` — ATAC / DNA Fragments

```json
{
  "total_fragments": 103658536,
  "num_unique_fragments": 85000000,
  "frac_duplicates": 0.18,
  "frac_fragment_in_nucleosome_free_region": 0.35,
  "frac_fragment_flanking_single_nucleosome": 0.28,
  "size_breakdown": {
    "total": 82000000,
    "nfr": 0.36,
    "mono_nucleosome": 0.29,
    "multi_nucleosome": 0.35
  }
}
```

| Symptom | Likely Cause | Fix |
| --- | --- | --- |
| Very low `num_unique_fragments` relative to `sequenced_reads` | Broken barcodes collapsing fragments or wrong Tn5 shifts | Check `frac_valid_barcode` and confirm `shift_left=4, shift_right=-5` |
| `frac_duplicates > 0.8` | Low library complexity, PCR over-amplification, or mis-sliced barcode | Rule out barcode slicing issues first |
| `frac_fragment_in_nucleosome_free_region < 0.1` | Wrong Tn5 offset or mis-sliced `gdna` boundaries | Keep default Tn5 shifts and verify `gdna` region |
| Both NFR and mono-nucleosome fractions near 0 | Abnormal insert size distribution or broken pairing | Check `frac_properly_paired` |

## `long_read`

```json
{
  "total_reads": 100000,
  "orientation": {"forward": 48000, "reverse": 50000, "undetermined": 2000},
  "composite_alignment": {"pass": 96000, "fail": 4000},
  "barcode_extraction": {"success": 91000, "fail": 9000},
  "consensus": {"outer_barcode": {"attempted": 91000, "intersection_hit": 88000, "intersection_miss": 3000}},
  "umi_extraction": {"success": 89000, "fail": 2000}
}
```

Keys under `consensus` come from shared barcode region `name` values. `umi_extraction` appears only when a UMI region is present.

| Symptom | Likely Cause | Fix |
| --- | --- | --- |
| Low `barcode_extraction.success` | Wrong fixed anchor sequences, < 12 bp fixed anchors, or missing whitelist | Run `assay.validate(check_files=True)` and verify anchor sequences |
| High `composite_alignment.fail` | Orientation or end-region order mismatch | Verify `strand: unstranded` and 5'→3' region order |
| High `consensus.*.intersection_miss` | 5' and 3' barcode copies disagree (usually `reverse_complement` mismatch) | Check `reverse_complement: true` on 3' barcode regions |
| High `orientation.undetermined` | Adapters already trimmed upstream, leaving insufficient anchors | Remove trimmed adapters from `library_spec` and adjust `primer_id` |

## Runtime Exceptions & Fixes

| Error | Cause | Fix |
| --- | --- | --- |
| `Duplicate region id: X` | Duplicate `region_id` in `library_spec` | Rename regions so every `region_id` is unique |
| `error: .../chrName.txt: No such file` (panic) | Invalid STAR index directory | Verify `SA`, `SAindex`, `chrName.txt` exist before constructing `Star(...)` |
| `strandedness must be provided for RNA gene quantification` | Missing strandedness for RNA | Set `chemistry_strandedness` in assay or pass `strandedness=` to `GeneQuantificationSink` |
| `transcriptome_index (...) and gtf (...) are mutually exclusive` | Both annotation sources passed | Provide at most one |
| `Read '...' in short-read assay ... cannot use strand=unstranded` | `unstranded` read in short-read mode | Use `pos`/`neg` or remove `with_sequencing_type("short-read")` |
| `fasta is required when build_if_missing=True` | Minimap2 index missing with no `fasta=` | Pass `fasta=` or an existing `.mmi` index |
| `Invalid assay structure ... nesting depth must be exactly 2 levels` | Nested regions under leaf children | Keep modality wrapper -> flat leaf children |
| `TypeError: sink must be precellar.sinks....` | Path string passed to `run_sink()` | Pass a Sink object |
| `RuntimeError: this alignment job has already been consumed` | `run_sink()` called twice on one job | Build a new job from `FastqPipeline` |

## Trial-Run Triage Order

1. `fastq.frac_reads_with_misformed_structure` — verify read slicing first; if this fails, fix seqspec before looking further.
2. `alignment.frac_valid_barcode` — verify barcode extraction and whitelist (`< 0.5` usually indicates a config error).
3. `alignment.frac_confidently_mapped` — verify reference genome (`< 0.5` indicates wrong species/build or contamination).
4. Sink-specific metrics — check `frac_antisense` (`> 0.5` means flipped strandedness), `frac_duplicates`, and ATAC fragment distributions.
