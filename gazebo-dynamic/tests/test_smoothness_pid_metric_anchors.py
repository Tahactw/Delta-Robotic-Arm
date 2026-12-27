"""smoothness_report.py metric names vs PID.md metric anchors (#1207).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "smoothness_report.py"
PID = GD / "PID.md"


class SmoothnessPidParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", PID.read_text(encoding="utf-8"))

    def test_smoothness_metric_names(self):
        for name in ("jerk", "velocity_sign_changes",
                     "velocity_sign_changes_per_min",
                     "near_cap_jerk", "near_cap_jerk_ratio",
                     "away_from_cap_jerk_mean_abs"):
            self.assertIn(name, self.script)
        self.assertIn("--max-jerk-p95", self.script)
        self.assertIn("--max-vel-p95", self.script)

    def test_pid_metric_anchors(self):
        self.assertIn("metrics error / settling / overshoot / torque",
                      self.flat)
        self.assertIn("hard cap 1.40 N·m", self.flat)
        self.assertIn("RMS err mrad", self.flat)
        self.assertIn("peak τ N·m", self.flat)
        self.assertIn("sat %", self.flat)

    def test_metric_set_divergence(self):
        # Divergence pinned: PID.md reports bench error/torque
        # metrics; smoothness jerk/sign-change metrics are absent.
        for name in ("jerk", "velocity_sign_changes", "near_cap"):
            self.assertNotIn(name, self.flat)
        self.assertNotIn("overshoot", self.script)


if __name__ == "__main__":
    unittest.main()
