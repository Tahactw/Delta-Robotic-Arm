"""Tests for scripts/torque_report.py (#234). Stdlib only.

All fixture CSVs are synthetic/test data, never measured runs; no
measured-torque claim. Saturation is counted against the 1.40 N*m cap.
Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import torque_report as tr  # noqa: E402

CAP = 1.40


def write_csv(directory, name, text):
    path = Path(directory) / name
    path.write_text(text, encoding="utf-8")
    return path


class TestParse(unittest.TestCase):
    def test_parse_seed(self):
        self.assertEqual(tr.parse_seed(Path("control_log_seed7.csv")), 7)
        self.assertEqual(tr.parse_seed(Path("control_log_seed_42.csv")), 42)
        self.assertEqual(tr.parse_seed(Path("x-seed-3.csv")), 3)
        self.assertIsNone(tr.parse_seed(Path("control_log.csv")))

    def test_parse_float(self):
        for raw in (None, "", "  ", "abc", "nan", "inf", "-inf"):
            self.assertIsNone(tr.parse_float(raw), raw)
        self.assertEqual(tr.parse_float(" -1.40 "), -1.40)
        self.assertEqual(tr.parse_float(2), 2.0)


class TestJointStats(unittest.TestCase):
    def test_cap_saturation_and_runs(self):
        samples = [(0.0, 1.40), (1.0, -1.40), (2.0, 0.7),
                   (3.0, None), (4.0, 1.5), (5.0, 1.27)]
        s = tr.joint_stats("tau0", samples, CAP)
        self.assertEqual(s.samples, 5)
        self.assertEqual(s.saturated_samples, 3)  # |tau| >= cap
        self.assertAlmostEqual(s.saturation_percent, 60.0)
        self.assertEqual(s.above_cap_samples, 1)  # only 1.5
        self.assertEqual(s.near_cap_samples, 4)  # >= 90% of cap
        self.assertEqual(s.peak_signed, 1.5)
        self.assertEqual(s.peak_time_s, 4.0)
        self.assertAlmostEqual(s.headroom, -0.1)
        self.assertEqual(s.saturation_episodes, 2)
        self.assertEqual(s.longest_saturated_run_samples, 2)
        self.assertAlmostEqual(s.longest_saturated_run_s, 1.0)
        self.assertEqual(s.first_saturated_time_s, 0.0)
        self.assertEqual(s.last_saturated_time_s, 4.0)
        self.assertAlmostEqual(s.mean, 3.47 / 5)
        self.assertAlmostEqual(
            s.rms, math.sqrt((1.96 + 1.96 + 0.49 + 2.25 + 1.27 ** 2) / 5))

    def test_empty_and_invalid_only(self):
        for samples in ([], [(0.0, None), (1.0, None)]):
            s = tr.joint_stats("tau1", samples, CAP)
            self.assertEqual(s.samples, 0)
            self.assertIsNone(s.saturation_percent)
            self.assertIsNone(s.peak_abs)
            self.assertEqual(s.saturation_episodes, 0)

    def test_just_below_cap_not_saturated(self):
        s = tr.joint_stats("tau0", [(0.0, 1.39), (1.0, -1.39)], CAP)
        self.assertEqual(s.saturated_samples, 0)
        self.assertEqual(s.near_cap_samples, 2)
        self.assertAlmostEqual(s.headroom, 0.01)


FIXTURE = (
    "t,tau0,torque1\n"
    "0,1.40,0\n"
    "1,0,-1.40\n"
    "2,abc,\n"
    "3,0.7,0.7\n"
)


class TestAnalyzeAggregateDuplicates(unittest.TestCase):
    def test_analyze_file_synthetic(self):
        with tempfile.TemporaryDirectory() as d:
            p = write_csv(d, "control_log_seed7.csv", FIXTURE)
            r = tr.analyze_file(p, CAP)
            self.assertEqual(r.seed, 7)
            self.assertEqual(r.rows, 4)
            self.assertEqual(r.torque_columns, ["tau0", "torque1"])
            self.assertEqual(r.torque_rows, 3)
            self.assertEqual(r.any_joint_saturated_rows, 2)
            self.assertAlmostEqual(r.any_joint_saturation_percent, 200.0 / 3)
            self.assertEqual(r.invalid_cells, 1)  # "abc"; blank not invalid
            by_col = {j.column: j for j in r.joints}
            self.assertEqual(by_col["tau0"].saturated_samples, 1)
            self.assertEqual(by_col["torque1"].saturated_samples, 1)

    def test_missing_file_and_bad_cap(self):
        r = tr.analyze_file(Path("/nonexistent/control_log_seed1.csv"), CAP)
        self.assertIn("file not found", r.warnings)
        with self.assertRaises(ValueError):
            tr.analyze_file(Path("x.csv"), 0)

    def test_duplicates_and_aggregate(self):
        with tempfile.TemporaryDirectory() as d:
            seeded = write_csv(d, "control_log_seed7.csv", FIXTURE)
            dupe = write_csv(d, "control_log.csv", FIXTURE)
            other = write_csv(d, "control_log_seed42.csv",
                              "t,tau0,torque1\n0,0,0\n1,1.40,0\n")
            reports = [tr.analyze_file(p, CAP)
                       for p in (dupe, seeded, other)]
            tr.mark_duplicates(reports)
            # Seeded filename is canonical among byte-identical logs.
            self.assertEqual(reports[0].duplicate_of, str(seeded))
            self.assertIsNone(reports[1].duplicate_of)
            self.assertIsNone(reports[2].duplicate_of)
            agg = tr.aggregate(reports, CAP)
            self.assertEqual(agg["files"], 3)
            self.assertEqual(agg["unique_files"], 2)
            self.assertEqual(agg["seeds"], [7, 42])
            self.assertEqual(agg["rows"], 6)
            tau0 = {j["column"]: j for j in agg["joints"]}["tau0"]
            self.assertEqual(tau0["samples"], 5)  # 3 + 2, dupe excluded
            self.assertEqual(tau0["saturated_samples"], 2)
            self.assertAlmostEqual(tau0["saturation_percent"], 40.0)
            self.assertEqual(tau0["seeds"], [7, 42])


if __name__ == "__main__":
    unittest.main()
