"""suction_seal.py constants vs SUCTION_TIGHTNESS.md seal anchors (#1176).

Pin only, distinct from #1019: recomputes steady-state lag c*v/k
against the doc before/after anchors. AST/text, never executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "suction_seal.py"
DOC = GD / "SUCTION_TIGHTNESS.md"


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


class SuctionSealLagRecompute(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.flat = re.sub(r"\s+", " ", DOC.read_text(encoding="utf-8"))

    def test_constants_exact(self):
        self.assertEqual(self.consts["K_N_PER_M"], 180.0)
        self.assertEqual(self.consts["C_N_S_PER_M"], 10.0)
        self.assertEqual(self.consts["CAP_N"], 8.0)
        self.assertEqual(self.consts["MASS_KG"], 0.05)

    def test_steady_lag_order_recompute(self):
        k, c = self.consts["K_N_PER_M"], self.consts["C_N_S_PER_M"]
        # Smoothstep carry 0.30 m / 1.2 s: mean speed 0.25 m/s,
        # peak 1.5x mean. Absolute-damping lag c*v/k at peak:
        lag_peak_mm = c * (1.5 * 0.30 / 1.2) / k * 1000
        self.assertAlmostEqual(lag_peak_mm, 20.83, delta=0.1)
        # Doc before anchors: mean 9.10 / p95 20.20 / max 20.31 mm.
        self.assertIn("9.10", self.flat)
        self.assertIn("20.20", self.flat)
        self.assertIn("20.31", self.flat)
        self.assertLess(20.31, lag_peak_mm + 1.0)

    def test_after_anchors_and_cap(self):
        self.assertIn("0.19", self.flat)
        self.assertIn("0.41", self.flat)
        # Gravity comp alone is far under cap.
        self.assertLess(self.consts["MASS_KG"] * 9.81,
                        self.consts["CAP_N"] / 10)


if __name__ == "__main__":
    unittest.main()
