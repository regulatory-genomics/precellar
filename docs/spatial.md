# Spatial RNA upstream processing

Stereo-seq uses the existing `FastqPipeline → STAR → GeneQuantificationSink`.
The spatial module adds CID validation and an output grid, not a second RNA pipeline.
`spatial` is a precellar-local seqspec modality extension.

## Supported profile

- R1: forward CID25 + UMI10; R2: cDNA100.
- One section, one Assay, one mask, one output resolution per job. Multiple lanes
  belong in the existing R1/R2 file lists, not separate sections.
- Mask: `bpMatrix_1`, uint64, `[height,width,1]`. Other datasets/slots and old
  `.bin`/`.pos` masks are explicitly unsupported.
- CID matching is **exact only**. Duplicate CIDs with conflicting positions are
  rejected as ambiguous; no arbitrary position is selected.
- UMI: 10 A/C/G/T bases, not all A, at most one base below Phred 10.
  Poly-T CID and invalid/absent CID are rejected before alignment.
- Existing gene assignment and directional UMI correction are retained. This is
  not a bit-identical SAW implementation or an image/tissue/cell segmentation tool.

The pinned STAR dependency embeds **STAR 2.7.2a** and fixes sjdbOverhang to 100.
Build a compatible reference with that version; newer indexes can terminate the
existing native STAR process rather than raise a Python exception. The smoke test
uses STAR 2.7.2a to avoid this existing aligner limitation.

## Run

This complete Python entry point accepts actual input paths; run it from the
repository root, or pass an absolute `--assay` path:

```python
import argparse
import precellar

parser = argparse.ArgumentParser()
for name in ("r1", "r2", "mask", "index", "output"):
    parser.add_argument("--" + name, required=True)
parser.add_argument(
    "--assay", default="skills/precellar-usage/templates/stereo_seq_cid25_umi10.yaml"
)
parser.add_argument("--bin-size", type=int, default=50)
parser.add_argument("--threads", type=int, default=8)
parser.add_argument(
    "--strandedness", required=True,
    choices=("forward", "reverse", "unstranded", "auto"),
)
args = parser.parse_args()

assay = precellar.Assay(args.assay)
assay.update_read("R1", fastq=args.r1, compute_md5=False)
assay.update_read("R2", fastq=args.r2, compute_md5=False)
layout = precellar.spatial.SpatialLayout.stereo_seq(
    args.mask, bin_size=args.bin_size
)
report = (
    precellar.FastqPipeline(assay, modality="spatial")
    .align_with(
        precellar.aligners.Star(args.index), num_threads=args.threads
    )
    .run_sink(precellar.sinks.GeneQuantificationSink(
        args.output, layout=layout, strandedness=args.strandedness,
    ))
)
print(report)
```

The template deliberately does not guess strandedness. Confirm it from the
experiment; `auto` delegates strand inference to the existing annotator.
Its primer entries mark unread sequencing boundaries, not certified adapter sequences.

`SpatialLayout` is immutable in Python and shared between pre-alignment
validation and quantification. Its factory loads and sorts the index once.
`bin_size` and `pitch_nm` are read-only properties.

### Common mistakes

- Do not turn CID into bin ID before deduplication. Two DNBs with the same gene
  and UMI are still two molecules. Only their **already deduplicated** counts sum.
- Do not use the ordinary barcode census/cell calling for spatial CID.
- Do not mix sections under one layout, or combine this profile with TFseq middleware.
- Do not overwrite source data or expect an existing output to be replaced.
  Spatial outputs are published without clobbering only after the complete run
  succeeds. Empty/failed results are not published.

## Coordinates and mask encoding

The format follows
[ST_BarcodeMap@075b272](https://github.com/STOmics/ST_BarcodeMap/tree/075b272bbdf9a3cf81fad50c3c1e85bbcad3cf86):

- Encoding is A=0, C=1, T=2, G=3, first base in the least significant two bits.
  For example C followed by 24 A encodes 1; a terminal C encodes `1 << 48`.
- Zero means an empty mask slot.
- `dnbInfo`: row offset, column offset, CID length, pitch in nm.
  Four elements, or six with the final two zero, are accepted.
- Coordinates are **mask-local**, `x=column, y=row`, matching that pinned reader.
  Offsets are preserved in metadata, not silently added to coordinates.
- Bin key is `(x // n, y // n)`, origin `(0,0)` independent of observed reads.
- `array_col/row` are the bin's first native grid coordinates.
- Physical coordinate is the mean of its theoretical grid-point centers:
  `(bin_index*n + (n-1)/2) * pitch_nm/1000`. Partial edge bins use the same grid.

At pitch 500 nm, bin50 has width 25 µm; the center of bin `(1,0)` is
`(37.25,12.25)` µm. These are not registered histology pixel coordinates.

## Output contract

| Field | Meaning |
| --- | --- |
| `X` | observed nonempty bins × genes, sparse uint32 raw molecule counts |
| `obs_names` | unique `bin:<bx>:<by>` |
| `obs["array_col"], obs["array_row"]` | bin origin in native grid units |
| `obsm["spatial"]` | float64 N×2, `(x,y)` bin centers, µm |
| `layers` | `spliced`, `unspliced`, `ambiguous`; their sum is X |
| `obsm["fragment_single"]` | existing genomic coverage, aggregated to the same rows |
| `uns["precellar_spatial"]` | schema version, profile, pitch, grid, mask/dataset/raw attrs, decoder revision |
| `…["provenance_json"]` | Assay/read declarations, source paths, sample ID, strandedness, annotation source and STAR index path/revision |

Rows keep the existing first-seen ordering; compare runs by bin/gene keys.
No image `uns["spatial"]`, tissue flag or cell mask is fabricated.
Mask/reference paths identify inputs, but are not content hashes. The real-data
verification script records mask and assay SHA-256 separately.

The existing writer uses Blosc. Register its HDF5 plugin before Python readback:

```python
import argparse
import anndata
import hdf5plugin  # registers Blosc with h5py

parser = argparse.ArgumentParser()
parser.add_argument("h5ad")
args = parser.parse_args()
adata = anndata.read_h5ad(args.h5ad)
print(adata.shape, adata.obsm["spatial"].shape)
```

## QC

`report["spatial"]` counts logical inserts reaching the spatial stage:

```text
input_inserts = exact_cid_inserts + unmatched_cid_inserts
              + ambiguous_cid_inserts + invalid_cid_inserts
exact_cid_inserts = accepted_inserts + invalid_umi_inserts
frac_exact_cid = exact_cid_inserts / input_inserts
```

The rate is null for empty input. All-miss nonempty input fails; no gene-count
bins also fails. Earlier FASTQ structure failures are in `report["fastq"]`, not
silently included in the spatial denominator. Bin count is
`report["gene_quantification"]["quantification"]["num_spatial_bins"]`.

## Verification and resource bounds

```bash
cargo test --workspace
cargo check --workspace --all-targets
python scripts/verify_spatial_sink.py --self-test --star /path/to/STAR-2.7.2a
```

Add `--barcode-map /path/to/ST_BarcodeMap-0.0.1` (built at the pinned revision
above) to independently check mask conversion and exact read mapping against the
official implementation. The script prints oracle input/tool hashes and read IDs.

The self-test creates tiny FASTQ/mask/reference inputs, runs STAR at bin1/bin50,
and independently reads H5AD with AnnData. It checks cross-CID molecule identity,
all matrix channels, coordinate units, QC, ordinary RNA compatibility,
preflight failures and no-clobber/error cleanup.

For a fixed real-data subset, pass `--r1`, `--r2`, `--mask`, `--index`,
`--strandedness`, and a **new** `--output-dir` to the same script. It writes both
bin1 and bin50, checks independent aggregation, and saves `verification.json`.
Prepare the subset and record selection provenance separately. Full-section runs
need storage for both outputs and must use the site's scheduler.

The compact layout index reserves at most 16 bytes per mask slot (~11.2 GB for
700 million slots), plus a decompression tile and sorting overhead. It is not a
full dense matrix or a string whitelist, but it is still a substantial index.
Counting retains the existing external-sort batching: a single extremely large
bin can exceed the nominal batch target. Whole-section performance and SAW/HESTA
comparisons require separate real-data validation.
