# Hi-C

Install `precellar[hic]`, then run:

```python
from precellar import hic

report = hic.run({
    "input": {"kind": "fastq", "r1": ["R1.fastq.gz"], "r2": ["R2.fastq.gz"]},
    "reference": {"path": "reference.fa", "aligner": "minimap2-sr"},
    "output": {"pairs": "contacts.pairs"},
    "threads": 8,
    "hic": {"stitch": True, "cut": True, "enzymes": ["^GATC"]}
})
```

The optional backend uses `hic-tailor-core`; the standalone hic-tailor Python
package and its bulk runner remain independent.

The initial precellar adapter supports `minimap2-sr` for short reads and
`minimap2-ont` for long reads. The reference is FASTA or a compatible minimap2
index. Existing hic-tailor BWA and minimap2 entry points remain available.
Omit `r2` for single-end input. Lists represent corresponding lanes of one
sample; `input.sample` records its name.

For a barcoded assay, replace `input` with:

```python
{"kind": "seqspec", "path": "assay.yaml", "modality": "dna",
 "correct_barcodes": True, "sample": "sample-A"}
```

This uses precellar's existing barcode policy and FASTQ annotation. Failed
corrections are filtered. Bulk input has no artificial barcode. Contacts retain
the corrected and raw barcode, raw barcode quality, UMI, sample and original ID.

`hic.stitch` defaults to false and explicitly enables the existing overlap/merge
algorithm when requested. The optional backend wheel is built with stitch
support. `cut` defaults to false and requires enzyme sites when enabled.
`min_frag_len=20`, `min_mapq=10`, and `parse_mode="legacy"` are the defaults.
Other parser modes are `walk-sequential`, `walk-overlap` and `walk-expand`.
Settings that are unknown or unsupported cause an error.

Set `reference.fragments_bed` to a BED3 restriction-fragment map to enable
fragment-based Hi-C classification. BED coordinates are converted to the
parser's 1-based coordinate convention at the application boundary.
The output includes `hic_type`, `frag1_id` and `frag2_id`; the returned report
also counts Hi-C classes. Empty, overlapping or invalid intervals are rejected.

Deduplication defaults to radius 3 and the `max` distance metric; `sum` is also
supported. Cells, samples, UMIs and strands are isolated. Transitive duplicate
chains survive batch and sort-run boundaries. Set `hic.dedup=False` to disable
it, or `output.unique_only=True` to suppress duplicate records. Flags and
duplicate parent IDs are emitted from the finalized contact stream.

Output is an uncompressed `.pairs` text file with 1-based contact positions.
The header declares all columns. It is grouped for cell-aware deduplication;
apply a genomic pairs sort before tools that require coordinate-indexed input.
The original file is replaced only after the run finishes successfully.
Interrupts, malformed mates and writer errors leave existing output intact.
Other existing output formats remain available in the standalone product.

`batch_size=4096` and `sort_run_records=100000` bound processing batches and
sort buffers. Merge fan-in is 64. Temporary runs are removed on success or
failure. `max_component_records=1000000` bounds pending geometric components;
exceeding it fails explicitly without changing deduplication semantics or
publishing partial output.

For local development, check out hic-tailor at
`../../../hic_tailor` relative to `precellar-core` (the existing project layout).
The path dependency points to the single shared source tree. Maturin source
distributions must bundle that dependency; a public Git revision can replace
the development path after the core is published. Build the base wheel at the
repository root and the optional wheel in `packages/precellar-hic`.
