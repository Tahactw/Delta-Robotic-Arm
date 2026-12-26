"""Classify/threshold tests for log_triage (#233). Agent 2."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import log_triage as lt


class ParseSeedsAndRuns(unittest.TestCase):
    def test_parse_seeds(self):
        self.assertEqual(lt.parse_seeds("7,42"), [7, 42])
        self.assertEqual(lt.parse_seeds(" 7 , 42 "), [7, 42])
        for bad in ("", " , ", "7,x"):
            with self.assertRaises(lt.DataError):
                lt.parse_seeds(bad)

    def test_runs(self):
        self.assertEqual(lt._runs([]), [])
        self.assertEqual(lt._runs([False, False]), [])
        self.assertEqual(lt._runs([True]), [1])
        self.assertEqual(lt._runs([True, True, False, True, False, True, True, True]),
                         [2, 1, 3])


class ClassifyBoundaries(unittest.TestCase):
    def setUp(self):
        self.th = lt.Thresholds(max_saturation_pct=5.0)

    def test_clean_at_boundaries(self):
        t = lt.SeedTriage(seed=7, missed_pick=0, closure_breach_rows=0,
                          saturation_bursts=0, saturation_pct=5.0)
        self.assertEqual(lt.classify(t, self.th).anomalies, [])

    def test_each_anomaly(self):
        cases = [
            ({"missed_pick": 1}, "missed_pick"),
            ({"closure_breach_rows": 1}, "closure_breach"),
            ({"saturation_bursts": 1}, "saturation_burst"),
            ({"saturation_pct": 5.000001}, "saturation_burst"),
            ({"stale_nonincreasing_t": 1}, "stale_rows"),
            ({"stale_gaps": 1}, "stale_rows"),
            ({"stale_frozen_rows": 1}, "stale_rows"),
        ]
        for kwargs, name in cases:
            t = lt.SeedTriage(seed=7, **kwargs)
            self.assertEqual(lt.classify(t, self.th).anomalies, [name], kwargs)

    def test_threshold_validation(self):
        lt.Thresholds().validate()
        for kwargs in ({"torque_cap": 0}, {"burst_rows": 0},
                       {"closure_warn_mm": 9, "closure_fail_mm": 1}):
            with self.assertRaises(lt.DataError):
                lt.Thresholds(**kwargs).validate()


if __name__ == "__main__":
    unittest.main()
