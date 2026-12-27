"""spin_check.py PROPOSED thresholds vs FOREARM_SPIN_AUDIT.md (#1174).

Pin only, distinct from #986: evaluates the audit's measured anchors
against each proposed threshold. AST/text, target never executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "spin_check.py"
DOC = GD / "FOREARM_SPIN_AUDIT.md"


def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            try:
                consts[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
    return consts


class SpinCheckThresholdEval(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.proposed = constants()["PROPOSED"]
        cls.flat = re.sub(r"\s+", " ", DOC.read_text(encoding="utf-8"))

    def test_proposed_exact(self):
        self.assertEqual(self.proposed, {
            "tau_fit_s": (0.05, 0.2), "episode_max_s": 1.0,
            "peak_rad_s": 20.0, "residual_rms_rad_s": 0.1})

    def test_measured_anchors_vs_thresholds(self):
        lo, hi = self.proposed["tau_fit_s"]
        for tau in (0.082, 0.112, 0.075, 0.084):
            self.assertTrue(lo <= tau <= hi, tau)
        self.assertIn("| tau_fit med |", self.flat)
        self.assertLessEqual(0.13, self.proposed["episode_max_s"])
        self.assertIn("episodes ≤0.13 s above 1 rad/s", self.flat)
        # Residual is the one proposed threshold NOT met.
        self.assertGreater(0.38, self.proposed["residual_rms_rad_s"])
        self.assertIn("residual RMS ≤0.38 rad/s", self.flat)

    def test_proposed_never_gates(self):
        script = SCRIPT.read_text(encoding="utf-8")
        self.assertIn("never change", script)
        self.assertIn("not gates", self.flat)


if __name__ == "__main__":
    unittest.main()
