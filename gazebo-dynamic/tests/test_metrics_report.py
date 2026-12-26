"""Tests for scripts/metrics_report.py (#214). Stdlib only.

All fixture CSVs are analytic/test data, never measured runs.
Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import metrics_report as mr  # noqa: E402


def write_csv(directory, name, text):
    path = Path(directory) / name
    path.write_text(text, encoding="utf-8")
    return path


class TestParseFloat(unittest.TestCase):
    def test_blank_and_non_numeric(self):
        for raw in (None, "", "   ", "abc", "1,5", "nan", "inf", "-inf"):
            self.assertIsNone(mr.parse_float(raw), raw)

    def test_numeric(self):
        self.assertEqual(mr.parse_float("1.5"), 1.5)
        self.assertEqual(mr.parse_float(" -2 "), -2.0)
        self.assertEqual(mr.parse_float(3), 3.0)


class TestSummarize(unittest.TestCase):
    def test_empty(self):
        s = mr.summarize([])
        self.assertEqual(s.count, 0)
        self.assertIsNone(s.mean)
        self.assertIsNone(s.rms)
        self.assertIsNone(s.max_abs)

    def test_known_values(self):
        s = mr.summarize([1.0, -2.0, 3.0])
        self.assertEqual(s.count, 3)
        self.assertAlmostEqual(s.mean, 2.0 / 3.0)
        self.assertAlmostEqual(s.mean_abs, 2.0)
        self.assertAlmostEqual(s.rms, math.sqrt(14.0 / 3.0))
        self.assertEqual(s.max, 3.0)
        self.assertEqual(s.max_abs, 3.0)


FIXTURE = (
    "t,tau0,tau1,tau2,closure_mm,serr\n"
    "0,1.40,0,0,0.5,0.01\n"
    "1,-1.40,1.39,0,1.5,-1\n"
    "2,0.7,,abc,2.5,0.03\n"
    "3,0,0,0,,\n"
)


class TestAnalyzeFile(unittest.TestCase):
    def test_saturation_per_joint_and_any_joint(self):
        with tempfile.TemporaryDirectory() as td:
            path = write_csv(td, "control_log_seed7.csv", FIXTURE)
            r = mr.analyze_file(path, mr.DEFAULT_TORQUE_LIMIT)
        self.assertEqual(r.seed, 7)
        self.assertEqual(r.rows, 4)
        self.assertEqual(r.duration_s, 3.0)
        self.assertEqual(r.torque_columns, ["tau0", "tau1", "tau2"])
        by_col = {j.column: j for j in r.torque_by_joint}
        # tau0 hits the 1.40 cap in 2 of 4 samples (both signs count).
        self.assertEqual(by_col["tau0"].samples, 4)
        self.assertEqual(by_col["tau0"].saturated_samples, 2)
        self.assertAlmostEqual(by_col["tau0"].saturation_percent, 50.0)
        self.assertAlmostEqual(by_col["tau0"].peak_abs, 1.40)
        # tau1 peaks at 1.39: below cap, blank cell skipped.
        self.assertEqual(by_col["tau1"].samples, 3)
        self.assertEqual(by_col["tau1"].saturated_samples, 0)
        # tau2 non-numeric cell skipped and counted invalid.
        self.assertEqual(by_col["tau2"].samples, 3)
        self.assertEqual(r.invalid_cells, 1)
        # Any-joint: rows 0 and 1 saturate.
        self.assertEqual(r.torque_rows, 4)
        self.assertEqual(r.torque_saturated_rows, 2)
        self.assertAlmostEqual(r.torque_saturation_percent, 50.0)
        self.assertAlmostEqual(r.torque_peak_abs, 1.40)
        # Closure: blank skipped; serr -1 sentinel excluded.
        self.assertEqual(r.closure.count, 3)
        self.assertAlmostEqual(r.closure.mean, 1.5)
        self.assertAlmostEqual(r.closure.max, 2.5)
        self.assertEqual(r.tracking["serr"].count, 2)
        self.assertAlmostEqual(r.tracking["serr"].mean_abs, 0.02)

    def test_missing_columns_warn_not_crash(self):
        with tempfile.TemporaryDirectory() as td:
            path = write_csv(td, "control_log.csv", "a,b\n1,2\n")
            r = mr.analyze_file(path, mr.DEFAULT_TORQUE_LIMIT)
        self.assertEqual(r.rows, 1)
        self.assertIsNone(r.torque_saturation_percent)
        self.assertEqual(r.closure.count, 0)
        joined = " ".join(r.warnings)
        self.assertIn("missing time column", joined)
        self.assertIn("missing torque columns", joined)
        self.assertIn("missing closure column", joined)

    def test_missing_file_and_bad_limit(self):
        r = mr.analyze_file(Path("/nonexistent/control_log.csv"), 1.40)
        self.assertEqual(r.rows, 0)
        self.assertIn("file not found", r.warnings)
        with self.assertRaises(ValueError):
            mr.analyze_file(Path("x.csv"), 0.0)

    def test_duplicate_marking_and_aggregate(self):
        with tempfile.TemporaryDirectory() as td:
            a = write_csv(td, "control_log_seed7.csv", FIXTURE)
            b = write_csv(td, "control_log_seed42.csv", FIXTURE)
            reports = [mr.analyze_file(p, 1.40) for p in (a, b)]
            mr.mark_duplicates(reports)
        self.assertIsNone(reports[0].duplicate_of)
        self.assertEqual(reports[1].duplicate_of, reports[0].path)
        agg = mr.aggregate(reports)
        self.assertEqual(agg["files"], 2)
        self.assertEqual(agg["unique_files"], 1)
        self.assertEqual(agg["rows"], 4)
        self.assertEqual(agg["torque_saturated_rows"], 2)


if __name__ == "__main__":
    unittest.main()
