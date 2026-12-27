"""Tests for scripts/suction_audit.py (#239). Stdlib only.

Synthetic fixtures only: analysis-code tests, no suction/dynamics
change and no physical claim. The spring term is a labelled proxy.
Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import suction_audit as sa  # noqa: E402

ENGAGE = 0.028
CAP_N = 8.0
K = 180.0


def write_csv(directory, name, text):
    path = Path(directory) / name
    path.write_text(text, encoding="utf-8")
    return path


class TestParse(unittest.TestCase):
    def test_parse_seed(self):
        self.assertEqual(sa.parse_seed(Path("control_log_seed7.csv")), 7)
        self.assertEqual(sa.parse_seed(Path("control_log_seed_42.csv")), 42)
        self.assertIsNone(sa.parse_seed(Path("control_log.csv")))

    def test_parse_float(self):
        for raw in (None, "", "  ", "abc", "nan", "inf"):
            self.assertIsNone(sa.parse_float(raw), raw)
        self.assertEqual(sa.parse_float(" -1 "), -1.0)
        self.assertEqual(sa.parse_float("0.028"), 0.028)


class TestPercentile(unittest.TestCase):
    def test_nearest_rank_boundaries(self):
        values = [0.05, 0.01, 0.03, 0.02, 0.04]  # unsorted on purpose
        self.assertEqual(sa.percentile_nearest_rank(values, 0.0), 0.01)
        self.assertEqual(sa.percentile_nearest_rank(values, 0.20), 0.01)
        self.assertEqual(sa.percentile_nearest_rank(values, 0.50), 0.03)
        self.assertEqual(sa.percentile_nearest_rank(values, 0.95), 0.05)
        self.assertEqual(sa.percentile_nearest_rank(values, 1.0), 0.05)
        self.assertEqual(sa.percentile_nearest_rank([0.02], 0.95), 0.02)


class TestSerrStats(unittest.TestCase):
    def test_known_values(self):
        s = sa.serr_stats([0.01, 0.028, 0.05], ENGAGE, CAP_N, K)
        self.assertEqual(s.samples, 3)
        self.assertAlmostEqual(s.mean_m, 0.088 / 3)
        self.assertEqual(s.median_m, 0.028)
        self.assertEqual(s.p95_m, 0.05)
        # Strictly below 28 mm: 0.028 itself does not count.
        self.assertEqual(s.below_engage_samples, 1)
        self.assertAlmostEqual(s.spring_proxy_peak_n, 9.0)  # proxy only
        self.assertEqual(s.spring_proxy_near_cap_samples, 1)
        self.assertEqual(s.spring_proxy_at_or_above_cap_samples, 1)

    def test_empty(self):
        s = sa.serr_stats([], ENGAGE, CAP_N, K)
        self.assertEqual(s.samples, 0)
        self.assertIsNone(s.mean_m)
        self.assertIsNone(s.p95_m)


class TestBuildEpisode(unittest.TestCase):
    def test_engages_then_latches_above_threshold(self):
        ep = sa.build_episode(
            1, [(0.0, 0.05), (1.0, 0.02), (2.0, 0.04),
                (3.0, -1.0), (4.0, None)], ENGAGE, K)
        self.assertTrue(ep.engaged)
        self.assertEqual(ep.engage_time_s, 1.0)
        self.assertEqual(ep.time_to_engage_s, 1.0)
        self.assertEqual(ep.above_engage_after_engagement_samples, 1)
        self.assertEqual(ep.below_engage_samples, 1)
        self.assertAlmostEqual(ep.below_engage_percent, 100.0 / 3)
        self.assertEqual(ep.serr_first_m, 0.05)
        self.assertEqual(ep.serr_min_m, 0.02)
        self.assertEqual(ep.serr_max_m, 0.05)
        self.assertEqual(ep.serr_last_m, 0.04)  # sentinel/None excluded
        self.assertEqual(ep.duration_s, 4.0)
        self.assertAlmostEqual(ep.spring_proxy_peak_n, 9.0)

    def test_never_engages_and_sentinel_only(self):
        ep = sa.build_episode(2, [(0.0, 0.05), (1.0, 0.028)], ENGAGE, K)
        self.assertFalse(ep.engaged)  # 0.028 is not < engage threshold
        self.assertIsNone(ep.time_to_engage_s)
        ep2 = sa.build_episode(3, [(0.0, -1.0), (1.0, None)], ENGAGE, K)
        self.assertFalse(ep2.engaged)
        self.assertIsNone(ep2.serr_min_m)
        self.assertIsNone(ep2.below_engage_percent)


FIXTURE = (
    "t,suction,serr\n"
    "0,0,-1\n"
    "1,1,0.05\n"
    "2,1,0.02\n"
    "3,0,-1\n"
    "4,1,0.06\n"
)


class TestAnalyzeAndDuplicates(unittest.TestCase):
    def test_analyze_file_synthetic(self):
        with tempfile.TemporaryDirectory() as d:
            p = write_csv(d, "control_log_seed7.csv", FIXTURE)
            r = sa.analyze_file(p, ENGAGE, CAP_N, K)
            self.assertEqual(r.seed, 7)
            self.assertEqual(r.commanded_samples, 3)
            self.assertEqual(len(r.episodes), 2)
            self.assertEqual(r.episodes_engaged, 1)
            self.assertEqual(r.sentinel_samples, 2)
            self.assertEqual(r.serr_commanded.samples, 3)
            # Second episode never engages: exactly one anomaly.
            self.assertEqual(r.anomalies, 1)

    def test_mark_duplicates_seeded_canonical(self):
        with tempfile.TemporaryDirectory() as d:
            seeded = write_csv(d, "control_log_seed7.csv", FIXTURE)
            dupe = write_csv(d, "control_log.csv", FIXTURE)
            other = write_csv(d, "control_log_seed42.csv",
                              "t,suction,serr\n0,1,0.01\n")
            reports = [sa.analyze_file(p, ENGAGE, CAP_N, K)
                       for p in (dupe, seeded, other)]
            sa.mark_duplicates(reports)
            self.assertEqual(reports[0].duplicate_of, str(seeded))
            self.assertIsNone(reports[1].duplicate_of)
            self.assertIsNone(reports[2].duplicate_of)
            agg = sa.aggregate(reports, ENGAGE, CAP_N, K)
            self.assertEqual(agg["unique_files"], 2)
            self.assertEqual(agg["seeds"], [7, 42])
            self.assertFalse(agg["force_logged"])


if __name__ == "__main__":
    unittest.main()
