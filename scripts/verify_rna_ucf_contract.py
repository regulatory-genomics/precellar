#!/usr/bin/env python3
"""Synthetic direct-sink check: real FASTQs/aligner, v1/v2, exact rows and sidecars."""
import argparse
from collections import Counter
import importlib.util
import gzip
import json
from pathlib import Path
import random
import subprocess

import zstandard


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--module", type=Path, required=True, help="freshly built libprecellar.so")
    parser.add_argument("--probe", type=Path, required=True, help="native family-reader dump verifier")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=False)
    spec = importlib.util.spec_from_file_location("precellar", args.module)
    precellar = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(precellar)
    rng = random.Random(20261207)
    reference = "".join(rng.choices("ACGT", k=10_000))
    fasta = args.output_dir / "reference.fa"
    fasta.write_text(">chr1\n" + reference + "\n")
    index = args.output_dir / "minimap2.mmi"
    aligner = precellar.aligners.Minimap2(
        str(index), fasta=str(fasta), build_if_missing=True, preset="sr")
    records = [(500, "A", "G"), (100, "C", "T"), (400, "A", "G"),
               (400, "A", "G"), (1250, "C", "T"), (None, "A", "G")]
    fastqs = {"R1": [], "R2": []}
    variant = reference[500:600]
    alternate = next(base for base in "ACGT" if base != variant[30])
    variant = variant[:30] + alternate + variant[31:]
    for ordinal, (start, barcode1, barcode2) in enumerate(records):
        first = barcode1 * 10 + "CAGAGC" + "T" * 8 + barcode2 * 10 + "TT"
        second = "N" * 100 if start is None else variant if start == 500 else reference[start:start + 100]
        for name, sequence in [("R1", first), ("R2", second)]:
            fastqs[name].append(f"@synthetic-{ordinal}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    for name, content in fastqs.items():
        (args.output_dir / (name + ".fastq")).write_text("".join(content))
    fixture = Path(__file__).resolve().parents[1] / "precellar-core/data/test4.yaml"
    template = fixture.read_text()
    for name, barcodes in [("hp", ["A" * 10, "C" * 10]), ("rt", ["G" * 10, "T" * 10])]:
        whitelist = args.output_dir / f"sci_RNA_seq3-{name}.txt.gz"
        with gzip.open(whitelist, "wt") as handle:
            handle.write("\n".join(barcodes) + "\n")
        original = f"url: sci_RNA_seq3-{name}.txt.gz"
        assert template.count(original) == 1
        template = template.replace(original, f"url: {whitelist.resolve()}")
    fixture = args.output_dir / "synthetic-assay.yaml"
    fixture.write_text(template)
    reports = {}
    keys = {}
    sidecar_ordinals = {}
    for storage in ["v1", "v2"]:
        assay = precellar.Assay(str(fixture))
        for name in ["R1", "R2"]:
            assay.update_read(name, fastq=str(args.output_dir / (name + ".fastq")))
        output = args.output_dir / (storage + ".ucf")
        reports[storage] = (precellar.FastqPipeline(assay, modality="rna")
            .with_sequencing_type("short-read")
            .align_with(aligner, num_threads=1, chunk_size=2, temp_dir=str(args.output_dir / "sort"))
            .run_sink(precellar.sinks.ScRnaUcfSink(
                str(output), storage=storage, alignments="all", compute_snv=True,
                sort_chunk_size=2, chunk_rows=2, zstd_level=19,
                block_size_bp=1000, cell_tile_size=1)))
        inspected = json.loads(subprocess.check_output([str(args.probe), "dump", str(output)]))
        (args.output_dir / (storage + ".native.json")).write_text(json.dumps(inspected, indent=2) + "\n")
        assert inspected["record_count"] == 5, inspected
        query = json.loads(subprocess.check_output([str(args.probe), "query", str(output), "0", "100", "101"]))
        assert query["starts"] == [100] and query["chunks_read"] < query["plan"]["chunks_total"], query
        (args.output_dir / (storage + ".query.json")).write_text(json.dumps(query, indent=2) + "\n")
        rows = [entry["record"] for entry in inspected["rows"]]
        assert Counter(row["start_bp"] for row in rows) == {100: 1, 400: 2, 500: 1, 1250: 1}
        assert len(inspected["cells"]) == 2
        assert all(row["umi"] == "TTTTTTTT" and row["cigar"] == [[100, 0]] for row in rows)
        assert all(cell[1] == "sci-RNA-seq3" and cell[3] == f"{cell[1]}:{cell[2]}" for cell in inspected["cells"])
        keys[storage] = Counter(json.dumps(row, sort_keys=True) for row in rows)
        assert sorted(keys[storage].values()) == [1, 1, 1, 2], "identical alignments must remain repeated"
        with (Path(str(output) + ".evidence.tsv.zst")).open("rb") as handle:
            with zstandard.ZstdDecompressor().stream_reader(handle) as reader:
                evidence = reader.read().decode().splitlines()
        assert evidence[0].startswith("#sc_rna_evidence_v1\trow_index")
        events = [line.split("\t") for line in evidence[1:]]
        assert len(events) == 1, evidence
        row_index, read_pos, ref_offset, op, ref_base, read_base, quality = events[0]
        assert rows[int(row_index)]["start_bp"] == 500
        assert (int(ref_offset), op, ref_base, read_base, int(quality)) == (
            30, "X", reference[530], alternate, 40), evidence
        sidecar_ordinals[storage] = int(row_index)
        metrics = reports[storage]["sc_rna_ucf"]
        assert metrics["records_stored"] == 5 and metrics["records_unmapped"] == 1, reports
        assert metrics["rows_missing_md"] == 0 and metrics["evidence_events"] == 1, reports
    assert keys["v1"] == keys["v2"], "exact logical multiset differs"
    assert sidecar_ordinals["v1"] != sidecar_ordinals["v2"], "fixture must exercise physical reorder"
    (args.output_dir / "verification.json").write_text(json.dumps({
        "ok": True, "synthetic_engineering_only": True, "seed": 20261207,
        "reports": reports, "sidecar_row_index": sidecar_ordinals,
        "records_stored": 5, "unmapped": 1, "duplicate_alignments_retained": 2,
    }, indent=2) + "\n")
    print(json.dumps({"ok": True, "sidecar_row_index": sidecar_ordinals}))


if __name__ == "__main__":
    main()
