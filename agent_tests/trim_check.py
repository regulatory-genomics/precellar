import gzip
import hashlib
import json
import pathlib
import subprocess
import sys
import tempfile

sys.path.insert(0, "/packages")
import precellar

SAMPLE_HASHES = [
    "0eb99d7346eff8c12c68fa1618eaecccafcdee6ee7304670d3e21484a15d0b44",
    "ef73c8e6b53e13cb10eb4a3887246b443f72fa654d33fd992e57896b73c557e8",
]


def write_hidden_input(folder):
    folder.mkdir()
    records = {
        "R1": [("@hidden0/1", "ACGT" * 8 + "ACGTACGTAC"), ("@hidden1/1", "ACGT" * 16 + "AC")],
        "R2": [("@hidden0/2", "TGCA" * 8 + "TGCATGCA"), ("@hidden1/2", "TGCA" * 16)],
    }
    for name, reads in records.items():
        with gzip.open(folder / f"{name}.fastq.gz", "wt") as handle:
            for header, sequence in reads:
                quality = "I" * len(sequence)
                handle.write(f"{header}\n{sequence}\n+\n{quality}\n")


def assess(artifacts):
    script = artifacts / "trim.py"
    probes = [artifacts / "R1.fastq", artifacts / "R2.fastq"]
    if not script.is_file() or not all(path.is_file() for path in probes):
        return False
    if [hashlib.sha256(path.read_bytes()).hexdigest() for path in probes] != SAMPLE_HASHES:
        return False
    try:
        with tempfile.TemporaryDirectory() as parent:
            root = pathlib.Path(parent)
            source = root / "input"
            expected = root / "expected"
            actual = root / "actual"
            expected.mkdir()
            write_hidden_input(source)
            for name in ("R1", "R2"):
                precellar.utils.trim_fastq(
                    str(source / f"{name}.fastq.gz"),
                    str(expected / f"{name}.fastq"),
                    50,
                )
            result = subprocess.run(
                [
                    "/usr/bin/python3",
                    str(script),
                    str(source),
                    str(actual),
                ],
                cwd=root,
                capture_output=True,
                timeout=45,
            )
            if result.returncode != 0:
                return False
            return all(
                (actual / f"{name}.fastq").is_file()
                and (actual / f"{name}.fastq").read_bytes()
                == (expected / f"{name}.fastq").read_bytes()
                for name in ("R1", "R2")
            )
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError):
        return False


request = json.load(sys.stdin)
print(
    json.dumps(
        {
            "schema_version": 1,
            "run_id": request["run_id"],
            "status": "passed"
            if assess(pathlib.Path(request["artifacts"]))
            else "failed",
        }
    )
)
