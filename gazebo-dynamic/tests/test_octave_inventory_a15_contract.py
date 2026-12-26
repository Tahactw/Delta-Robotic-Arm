"""Static contract test for octave-pid-b/01-data-inventory-A15.md (#377).

Read-only: verifies cited source paths exist, measured PID seed7/42
Gazebo data is distinguished from analytic/bench data, and absent
series stay explicit not-measured. No simulation, no invented numbers.
"""
import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
INV = ROOT / "octave-pid-b" / "01-data-inventory-A15.md"


class TestOctaveInventoryA15Contract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.txt = INV.read_text(encoding="utf-8")

    def test_cited_full_paths_exist(self):
        cited = sorted(set(re.findall(
            r"`([A-Za-z0-9_./-]+/[A-Za-z0-9_./-]+\.(?:csv|json|md|png|svg|mp4))`",
            self.txt)))
        self.assertGreaterEqual(len(cited), 8)
        for path in cited:
            self.assertTrue((ROOT / path).exists(), f"cited path missing: {path}")

    def test_measured_seed_logs_distinguished(self):
        for token in ("control_log_seed7.csv", "control_log_seed42.csv",
                      "Gazebo-measured log", "seed 7", "seed 42",
                      "Measured (existing Gazebo)"):
            self.assertIn(token, self.txt)

    def test_analytic_labelled_not_gazebo(self):
        for token in ("analytic model, not Gazebo",
                      'explicitly "not Gazebo-measured"',
                      "analytic_model_not_gazebo",
                      "never present analytic values as Gazebo-measured"):
            self.assertIn(token, self.txt)

    def test_not_measured_gaps_explicit(self):
        for token in ("not-measured",
                      "PD (ki=0) Gazebo control log",
                      "Raw time series for the step bench",
                      "Settling time in analytic",
                      "no payload field in control-log columns"):
            self.assertIn(token, self.txt)

    def test_no_invented_measured_pd(self):
        # PD must not be presented as Gazebo-measured anywhere.
        self.assertNotIn("PD Gazebo-measured", self.txt)
        self.assertIn("mark PD Gazebo response `not-measured`", self.txt)


if __name__ == "__main__":
    unittest.main()
