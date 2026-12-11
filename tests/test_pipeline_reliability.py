"""Synthetic regressions requiring no genomic data or external tools."""
import importlib.util
import pathlib
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = pathlib.Path(__file__).resolve().parents[1]


def load_script(filename, argv):
    spec = importlib.util.spec_from_file_location(filename, ROOT / "scripts" / filename)
    module = importlib.util.module_from_spec(spec)
    with patch.object(sys, "argv", argv):
        spec.loader.exec_module(module)
    return module


class IntervalTests(unittest.TestCase):
    def setUp(self):
        self.mod = load_script("12_call_variants.py", ["12_call_variants.py"])

    def test_nested_intervals_and_vcf_boundaries(self):
        intervals = [(10, 1000)] + [(i, i + 1) for i in range(20, 120)]
        merged = {"chr1": self.mod.merge_intervals(intervals)}
        self.assertFalse(self.mod.in_iv(merged, "chr1", 10))
        self.assertTrue(self.mod.in_iv(merged, "chr1", 11))
        self.assertTrue(self.mod.in_iv(merged, "chr1", 900))
        self.assertTrue(self.mod.in_iv(merged, "chr1", 1000))
        self.assertFalse(self.mod.in_iv(merged, "chr1", 1001))
        self.assertFalse(self.mod.in_iv(merged, "chr2", 900))

    def test_touching_and_disjoint_intervals(self):
        self.assertEqual(self.mod.merge_intervals([(4, 7), (0, 4), (10, 12)]),
                         [(0, 7), (10, 12)])


class SchedulerTests(unittest.TestCase):
    def test_lift_requires_both_direct_alignments(self):
        with tempfile.TemporaryDirectory() as directory:
            mod = load_script("run_full.py", ["run_full.py", "samples.tsv", directory])
            chunks = pathlib.Path(directory) / "chunks" / "sample"
            chunks.mkdir(parents=True)
            (chunks / "c000.fq.gz").write_bytes(b"synthetic")
            mod.expand_after_trim("sample", 1)
            self.assertEqual(mod.by_name["sample.cn1_to_hs37d5.lift"].deps,
                             {"sample.cn1.merge", "sample.hs37d5.merge"})

    def test_failed_and_blocked_tasks_return_nonzero(self):
        with tempfile.TemporaryDirectory() as directory:
            sheet = pathlib.Path(directory) / "samples.tsv"
            sheet.write_text("sample\tgz_bytes\nsample\t1\n")
            mod = load_script("run_full.py", ["run_full.py", str(sheet), directory, "48"])
            def fail():
                raise RuntimeError("synthetic failure")
            def build(samples):
                mod.add(mod.Task("failing", 1, 1, fail))
                mod.add(mod.Task("blocked", 1, 1, lambda: None, deps=["failing"]))
            with patch.object(mod, "build", build), patch.object(mod, "check_run_manifest"):
                self.assertEqual(mod.main(), 1)
            self.assertFalse((pathlib.Path(directory) / "done" / "failing.done").exists())


if __name__ == "__main__":
    unittest.main()
