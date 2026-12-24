#!/usr/bin/env python3
"""Verify the spatial sink with synthetic data or supplied Stereo-seq inputs.

Self-test needs matching STAR 2.7.2a (--star or PATH), anndata, scipy, h5py
and hdf5plugin (the existing H5AD writer uses Blosc compression).
It writes only inside --output-dir (required for real data), never the inputs.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

import anndata
import h5py
import hdf5plugin  # noqa: F401 -- registers the existing writer's Blosc filter
import numpy as np
import precellar
from scipy import sparse


TEMPLATE = Path(__file__).resolve().parents[1] / "skills/precellar-usage/templates/stereo_seq_cid25_umi10.yaml"


def assay_for(template, r1, r2):
    assay = precellar.Assay(str(template))
    assay.update_read("R1", fastq=str(r1), compute_md5=False)
    assay.update_read("R2", fastq=str(r2), compute_md5=False)
    return assay


def run(assay, index, mask, output, size, strand, threads=2, chunk_size=10_000_000):
    layout = precellar.spatial.SpatialLayout.stereo_seq(mask, bin_size=size)
    return (
        precellar.FastqPipeline(assay, modality="spatial")
        .with_sequencing_type("short-read")
        .align_with(precellar.aligners.Star(index), num_threads=threads, chunk_size=chunk_size)
        .run_sink(precellar.sinks.GeneQuantificationSink(
            output, layout=layout, strandedness=strand,
        ))
    )


def verify_pair(native, binned):
    assert native.var_names.equals(binned.var_names)
    rows = {
        (int(x), int(y)): i
        for i, (x, y) in enumerate(zip(binned.obs.array_col, binned.obs.array_row))
    }
    size = int(binned.uns["precellar_spatial"]["bin_size"])
    dest = [rows[(int(x) // size * size, int(y) // size * size)]
            for x, y in zip(native.obs.array_col, native.obs.array_row)]
    aggregate = sparse.csr_matrix(
        (np.ones(len(dest), dtype=np.uint32), (dest, np.arange(len(dest)))),
        shape=(binned.n_obs, native.n_obs),
    )
    for key in ("X", "spliced", "unspliced", "ambiguous", "fragment_single"):
        if key == "X":
            a, b = native.X, binned.X
        elif key == "fragment_single":
            a, b = native.obsm[key], binned.obsm[key]
        else:
            a, b = native.layers[key], binned.layers[key]
        assert (aggregate @ a != b).nnz == 0, key
    for adata in (native, binned):
        assert (adata.X != sum(adata.layers[k] for k in ("spliced", "unspliced", "ambiguous"))).nnz == 0
        meta = adata.uns["precellar_spatial"]
        assert meta["units"] == "um" and meta["coordinate_system"] == "mask-local"
        expected = np.column_stack((adata.obs.array_col, adata.obs.array_row))
        expected = (expected + (int(meta["bin_size"]) - 1) / 2) * int(meta["pitch_nm"]) / 1000
        np.testing.assert_array_equal(adata.obsm["spatial"], expected)
        assert adata.obsm["spatial"].shape == (adata.n_obs, 2)
        assert adata.X.dtype == np.uint32
        assert adata.obs_names.is_unique


def expect_error(action, contains):
    try:
        action()
    except Exception as error:
        assert contains.lower() in str(error).lower(), str(error)
    else:
        raise AssertionError(f"expected error containing {contains!r}")


def self_test(root, star, barcode_map=None):
    assert hasattr(precellar, "spatial"), "precellar spatial API is missing"
    root.mkdir(parents=True, exist_ok=True)
    rng = random.Random(9)
    genome = "".join(rng.choices("ACGT", k=12000))
    fasta = root / "genome.fa"
    fasta.write_text(">chr1\n" + genome + "\n")
    gtf = root / "genes.gtf"
    gtf.write_text(
        'chr1\ttest\texon\t1001\t1800\t.\t+\t.\tgene_id "gene1"; transcript_id "tx1"; gene_name "Gene1";\n'
        'chr1\ttest\texon\t3001\t3800\t.\t+\t.\tgene_id "gene2"; transcript_id "tx2"; gene_name "Gene2";\n'
    )
    index = root / "index"
    index.mkdir()
    subprocess.run([star, "--runMode", "genomeGenerate", "--genomeDir", str(index),
                    "--genomeFastaFiles", str(fasta), "--sjdbGTFfile", str(gtf),
                    "--genomeSAindexNbases", "3", "--genomeChrBinNbits", "12",
                    "--sjdbOverhang", "100", "--runThreadN", "2",
                    "--outFileNamePrefix", str(root / "star-")], check=True)
    mask = root / "mask.h5"
    data = np.zeros((8, 52, 1), dtype=np.uint64)
    for y, x, cid in ((2, 1, 1), (3, 49, 2), (6, 50, 3)):
        data[y, x, 0] = cid
    with h5py.File(mask, "w") as handle:
        dataset = handle.create_dataset("bpMatrix_1", data=data, chunks=(2, 4, 1), compression="gzip")
        dataset.attrs["dnbInfo"] = np.array([38220, 55860, 25, 500, 0, 0], dtype="uint32")
    cids = ["C" + "A" * 24, "T" + "A" * 24, "G" + "A" * 24]
    inserts = [
        (cids[0], "C" * 10, 1100), (cids[0], "C" * 10, 1100),
        (cids[0], "C" * 9 + "T", 1100),  # directional correction, same CID
        (cids[1], "C" * 10, 1100),       # same UMI, different CID: retain
        (cids[2], "G" * 10, 1100),
        (cids[0], "G" * 10, 3100),      # second gene
        (cids[0], "A" * 10, 1100),      # invalid UMI
        ("CC" + "A" * 23, "C" * 10, 1100),  # CID absent from mask
    ]
    r1, r2 = root / "R1.fq", root / "R2.fq"
    for path, seqs in ((r1, [c + u for c, u, _ in inserts]),
                       (r2, [genome[p:p + 100] for _, _, p in inserts])):
        path.write_text("".join(f"@read{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(seqs)))
    assay = assay_for(TEMPLATE, r1, r2)
    if barcode_map:
        converted = root / "mask.txt"
        subprocess.run([barcode_map, "--in", str(mask), "--out", str(converted), "--action", "3"], check=True)
        positions = {}
        for line in converted.read_text().splitlines():
            cid, x, y = line.split()
            positions[cid] = (int(x), int(y))
        assert positions == dict(zip(cids, [(1, 2), (49, 3), (50, 6)]))
        mapped = root / "official.fq.gz"
        subprocess.run([barcode_map, "--in", str(mask), "--in1", str(r1), "--in2", str(r2),
                        "--out", str(mapped), "--mismatch", "0", "--thread", "2"], check=True)
        with gzip.open(mapped, "rt") as handle:
            headers = [line.rstrip() for i, line in enumerate(handle) if i % 4 == 0]
        observed = {}
        for header in headers:
            name, *tags = header.lstrip("@").split("|||")
            position = next(tag[5:] for tag in tags if tag.startswith("CB:Z:"))
            observed[name] = tuple(map(int, position.split("_")))
        assert observed == {
            "read0": (1, 2), "read1": (1, 2), "read2": (1, 2),
            "read3": (49, 3), "read4": (50, 6), "read5": (1, 2),
        }
        print("ORACLE " + json.dumps({
            "mask_sha256": hashlib.sha256(mask.read_bytes()).hexdigest(),
            "r1_sha256": hashlib.sha256(r1.read_bytes()).hexdigest(),
            "r2_sha256": hashlib.sha256(r2.read_bytes()).hexdigest(),
            "barcode_map_sha256": hashlib.sha256(Path(barcode_map).read_bytes()).hexdigest(),
            "positions": positions, "accepted_read_ids": sorted(observed),
        }, sort_keys=True))
    reports = []
    for size in (1, 50):
        reports.append(run(assay, index, mask, root / f"bin{size}.h5ad", size, "unstranded", chunk_size=150))
    native, binned = [anndata.read_h5ad(root / f"bin{n}.h5ad") for n in (1, 50)]
    verify_pair(native, binned)
    provenance = json.loads(native.uns["precellar_spatial"]["provenance_json"])
    assert provenance.get("reference_index") == str(index)
    assert provenance.get("strandedness") == "unstranded"
    assert provenance.get("source_paths") == [str(r1), str(r2)]
    assert native.shape == (3, 2) and binned.shape == (2, 2)
    np.testing.assert_array_equal(
        native[["bin:1:2", "bin:49:3", "bin:50:6"], ["gene1", "gene2"]].X.toarray(),
        [[1, 1], [1, 0], [1, 0]],
    )
    assert int(native.X.sum()) == 4
    for report in reports:
        qc = report["spatial"]
        assert qc["input_inserts"] == 8
        assert qc["exact_cid_inserts"] == 7 and qc["accepted_inserts"] == 6
        assert report["gene_quantification"]["quantification"]["num_unique_umi"] == 4
    # The unconfigured RNA path must keep its existing output schema.
    rna_template = root / "rna.yaml"
    rna_template.write_text(TEMPLATE.read_text().replace("spatial", "rna"))
    rna = assay_for(rna_template, r1, r2)
    (
        precellar.FastqPipeline(rna, modality="rna")
        .with_sequencing_type("short-read")
        .align_with(precellar.aligners.Star(index), num_threads=2)
        .run_sink(precellar.sinks.GeneQuantificationSink(root / "rna.h5ad", strandedness="unstranded"))
    )
    ordinary = anndata.read_h5ad(root / "rna.h5ad")
    assert "spatial" not in ordinary.obsm and "precellar_spatial" not in ordinary.uns
    layout = precellar.spatial.SpatialLayout.stereo_seq(mask)
    sink = lambda p: precellar.sinks.GeneQuantificationSink(p, layout=layout, strandedness="unstranded")
    job = lambda a, m="spatial": precellar.FastqPipeline(a, modality=m).align_with(object())
    expect_error(lambda: job(assay).run_sink(precellar.sinks.GeneQuantificationSink(root / "missing.h5ad")), "layout")
    expect_error(lambda: job(assay, "rna").run_sink(sink(root / "wrong.h5ad")), "spatial")
    expect_error(lambda: job([assay, assay]).run_sink(sink(root / "multi.h5ad")), "one assay")
    long_job = precellar.FastqPipeline(assay, modality="spatial").with_sequencing_type("long-read").align_with(object())
    expect_error(lambda: long_job.run_sink(sink(root / "long.h5ad")), "short-read")
    expect_error(lambda: precellar.spatial.SpatialLayout.stereo_seq(mask, bin_size=0), "bin_size")
    expect_error(lambda: precellar.spatial.SpatialLayout.stereo_seq(root / "absent.h5"), "mask")
    sentinel = root / "exists.h5ad"
    sentinel.write_bytes(b"preserve me")
    expect_error(lambda: job(assay).run_sink(sink(sentinel)), "exist")
    assert sentinel.read_bytes() == b"preserve me"
    # No gene assignments: never publish an empty success file.
    r2.write_text("".join(f"@read{i}\n{'N'*100}\n+\n{'I'*100}\n" for i in range(len(inserts))))
    failed = root / "failed.h5ad"
    expect_error(lambda: run(assay, index, mask, failed, 50, "unstranded"), "no spatial bins")
    assert not failed.exists()
    print("PASS: spatial API, counts, bin1→bin50, QC, coordinates, and no-clobber/error cleanup")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--star", default=shutil.which("STAR"))
    parser.add_argument("--barcode-map", help="optional pinned ST_BarcodeMap executable for synthetic oracle checks")
    parser.add_argument("--assay", type=Path, default=TEMPLATE)
    for arg in ("r1", "r2", "mask", "index", "output-dir"):
        parser.add_argument(f"--{arg}", type=Path)
    parser.add_argument("--strandedness", choices=("forward", "reverse", "unstranded", "auto"), default="reverse")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    if args.self_test:
        assert hasattr(precellar, "spatial"), "precellar spatial API is missing"
        if not args.star:
            parser.error("--self-test needs STAR on PATH or --star")
        with tempfile.TemporaryDirectory(prefix="precellar-spatial-") as temp:
            self_test(Path(temp), args.star, args.barcode_map)
        return
    if not all((args.r1, args.r2, args.mask, args.index, args.output_dir)):
        parser.error("real-data mode requires --r1 --r2 --mask --index --output-dir")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    assay = assay_for(args.assay, args.r1, args.r2)
    reports = {}
    for size in (1, 50):
        reports[str(size)] = run(assay, args.index, args.mask, args.output_dir / f"bin{size}.h5ad",
                                 size, args.strandedness, args.threads)
    verify_pair(*(anndata.read_h5ad(args.output_dir / f"bin{n}.h5ad") for n in (1, 50)))
    manifest = {"inputs": {k: str(getattr(args, k).resolve()) for k in ("r1", "r2", "mask", "index", "assay")},
                "precellar_version": precellar.__version__, "reports": reports}
    for key in ("mask", "assay"):
        digest = hashlib.sha256()
        with getattr(args, key).open("rb") as handle:
            for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
                digest.update(block)
        manifest[f"{key}_sha256"] = digest.hexdigest()
    (args.output_dir / "verification.json").write_text(json.dumps(manifest, indent=2))
    print("PASS: independent bin1→bin50 aggregation; see verification.json")


if __name__ == "__main__":
    main()
