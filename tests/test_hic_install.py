"""Run against installed wheels; EXPECT_HIC=1 also requires both Hi-C products."""
import importlib.util
import os
from pathlib import Path
import random
import signal
import subprocess
import sys
import tempfile
import threading
import unittest

EXPECT_HIC = os.environ.get("EXPECT_HIC") == "1"


def make_fixture(root):
    rng = random.Random(7)
    reference = "".join(rng.choices("ACGT", k=6000))
    (root / "ref.fa").write_text(">chr1\n" + reference + "\n")
    for name, start in [("r1.fq", 1000), ("r2.fq", 4000)]:
        sequence = reference[start:start + 150]
        (root / name).write_text("".join(
            f"@{read}\n{sequence}\n+\n{'I' * 150}\n" for read in ["a", "b"]
        ))


def config_for(root):
    return {
        "input": {"kind": "fastq", "r1": [str(root / "r1.fq")], "r2": [str(root / "r2.fq")]},
        "reference": {"path": str(root / "ref.fa"), "aligner": "minimap2-sr"},
        "output": {"pairs": str(root / "contacts.pairs")},
        "threads": 2, "hic": {"batch_size": 1, "sort_run_records": 1},
    }


class InstallationTests(unittest.TestCase):
    def test_base_submodule_paths(self):
        import importlib
        import precellar
        for name in ["aligners", "sinks", "utils", "examples", "middleware"]:
            self.assertIs(importlib.import_module("precellar." + name), getattr(precellar, name))

    def test_base_exports(self):
        import precellar
        for name in ["Assay", "FastqPipeline", "AlignmentJob", "make_fastq", "aligners", "sinks"]:
            self.assertTrue(hasattr(precellar, name), name)
        self.assertEqual(precellar.__version__, "0.6.0")

    @unittest.skipIf(EXPECT_HIC, "checked in the base-only environment")
    def test_missing_adapter_has_install_hint(self):
        self.assertIsNone(importlib.util.find_spec("precellar_hic"))
        with self.assertRaisesRegex(ModuleNotFoundError, r"precellar\[hic\]"):
            from precellar import hic

    @unittest.skipUnless(EXPECT_HIC, "requires optional and standalone wheels")
    def test_both_import_orders(self):
        for imports in [
            "import hic_tailor; import precellar; from precellar import hic",
            "import precellar; from precellar import hic; import hic_tailor",
        ]:
            subprocess.run([sys.executable, "-c", imports], check=True)

    @unittest.skipUnless(EXPECT_HIC, "requires optional and standalone wheels")
    def test_optional_backend_repeats(self):
        from precellar import hic
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_fixture(root)
            config = config_for(root)
            for _ in range(2):
                report = hic.run(config)
                self.assertEqual((report["contacts"], report["duplicates"]), (2, 1))

    @unittest.skipUnless(EXPECT_HIC, "requires the standalone wheel")
    def test_standalone_pipeline_repeats(self):
        import hic_tailor
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_fixture(root)
            for i, threads in enumerate([1, 2]):
                pipeline = hic_tailor.pipeline.Pipeline(
                    r1_paths=[str(root / "r1.fq")], r2_paths=[str(root / "r2.fq")],
                    bwa_index=str(root / "ref.fa"), output_parquet=str(root / f"bulk-{i}.parquet"),
                    aligner="minimap2", minimap2_preset="sr", threads=threads,
                    enable_cut_mode=False, pairs_output=str(root / f"bulk-{i}.pairs.gz"),
                )
                pipeline.run()
                self.assertGreater((root / f"bulk-{i}.parquet").stat().st_size, 0)
                reader = hic_tailor.Reader(str(root / f"bulk-{i}.parquet"))
                self.assertIsNotNone(reader)

    @unittest.skipUnless(EXPECT_HIC, "requires the optional backend")
    def test_interrupt_keeps_existing_output(self):
        from precellar import hic
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_fixture(root)
            for name in ["r1.fq", "r2.fq"]:
                path = root / name
                path.write_text(path.read_text() * 10000)
            output = root / "contacts.pairs"
            output.write_text("existing")
            config = config_for(root)
            config["hic"].update(batch_size=128, sort_run_records=1000)
            interrupt = threading.Timer(0.02, lambda: os.kill(os.getpid(), signal.SIGINT))
            interrupt.start()
            try:
                with self.assertRaises(KeyboardInterrupt):
                    hic.run(config)
            finally:
                interrupt.cancel()
                interrupt.join()
            self.assertEqual(output.read_text(), "existing")


if __name__ == "__main__":
    unittest.main()
