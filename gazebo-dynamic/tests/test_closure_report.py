"""Tests for scripts/closure_report.py (#220). Stdlib only.

All fixtures are test data, never measured seed evidence; no physics claim.
Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import closure_report as cr  # noqa: E402


def write_csv(directory, name, text):
    path = os.path.join(directory, name)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return path


class TestPercentile(unittest.TestCase):
    def test_empty_raises(self):
        with self.assertRaises(ValueError):
            cr.percentile([], 95)

    def test_single_value(self):
        self.assertEqual(cr.percentile([2.5], 0), 2.5)
        self.assertEqual(cr.percentile([2.5], 95), 2.5)
        self.assertEqual(cr.percentile([2.5], 100), 2.5)

    def test_known_distribution_unsorted(self):
        values = [4.0, 0.0, 2.0, 0.5, 1.0]
        self.assertEqual(cr.percentile(values, 0), 0.0)
        self.assertEqual(cr.percentile(values, 50), 1.0)
        self.assertAlmostEqual(cr.percentile(values, 95), 3.6)
        self.assertEqual(cr.percentile(values, 100), 4.0)


class TestSummarize(unittest.TestCase):
    def test_threshold_counts_are_strictly_above(self):
        s = cr.summarize([1.0, 3.0], [1.0, 3.0])
        self.assertEqual(s["n"], 2)
        self.assertAlmostEqual(s["mean"], 2.0)
        self.assertAlmostEqual(s["p95"], 2.9)
        self.assertEqual(s["max"], 3.0)
        # Equal to a threshold is not a breach.
        self.assertEqual(s["breaches"], {1.0: 1, 3.0: 0})

    def test_known_values(self):
        s = cr.summarize([0.0, 0.5, 1.0, 2.0, 4.0], [1.0, 3.0])
        self.assertAlmostEqual(s["mean"], 1.5)
        self.assertAlmostEqual(s["p95"], 3.6)
        self.assertEqual(s["breaches"], {1.0: 2, 3.0: 1})


class TestReadClosure(unittest.TestCase):
    def test_fixture_csv_skips_blanks(self):
        with tempfile.TemporaryDirectory() as td:
            path = write_csv(td, "control_log_seed7.csv",
                             "t,closure_mm\n0,0.5\n1,\n2,1.5\n")
            self.assertEqual(cr.read_closure(path), [0.5, 1.5])

    def test_missing_column_names_found_columns(self):
        with tempfile.TemporaryDirectory() as td:
            path = write_csv(td, "control_log.csv", "t,tau0\n0,0.1\n")
            with self.assertRaises(ValueError) as ctx:
                cr.read_closure(path)
        msg = str(ctx.exception)
        self.assertIn("missing 'closure_mm' column", msg)
        self.assertIn("tau0", msg)

    def test_empty_column_raises(self):
        with tempfile.TemporaryDirectory() as td:
            path = write_csv(td, "control_log.csv", "t,closure_mm\n0,\n")
            with self.assertRaises(ValueError) as ctx:
                cr.read_closure(path)
        self.assertIn("empty", str(ctx.exception))


class TestDuplicates(unittest.TestCase):
    def test_digest_detects_identical_files(self):
        with tempfile.TemporaryDirectory() as td:
            a = write_csv(td, "control_log_seed7.csv", "closure_mm\n0.5\n")
            b = write_csv(td, "control_log_seed42.csv", "closure_mm\n0.5\n")
            c = write_csv(td, "control_log_seed9.csv", "closure_mm\n0.6\n")
            self.assertEqual(cr.file_digest(a), cr.file_digest(b))
            self.assertNotEqual(cr.file_digest(a), cr.file_digest(c))

    def test_report_flags_duplicate_and_passes(self):
        with tempfile.TemporaryDirectory() as td:
            a = write_csv(td, "control_log_seed7.csv", "closure_mm\n0.5\n")
            b = write_csv(td, "control_log_seed42.csv", "closure_mm\n0.5\n")
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                rc = cr.report([a, b], warn_mm=1.0, fail_mm=3.0)
        self.assertEqual(rc, 0)
        self.assertIn("byte-identical", out.getvalue())

    def test_report_fails_above_threshold(self):
        with tempfile.TemporaryDirectory() as td:
            a = write_csv(td, "control_log_seed7.csv", "closure_mm\n4.0\n")
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                rc = cr.report([a], warn_mm=1.0, fail_mm=3.0)
        self.assertEqual(rc, 1)
        self.assertIn("FAIL", out.getvalue())


if __name__ == "__main__":
    unittest.main()
