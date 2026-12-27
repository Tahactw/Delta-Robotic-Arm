"""spin_decay.py constants vs FOREARM_SPIN_AUDIT.md decay anchors (#1175).

Pin only, distinct from #1018: recomputes decay fractions from the
audit tau anchors. AST/text, target never executed.
"""
import math
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "spin_decay.py"
DOC = GD / "FOREARM_SPIN_AUDIT.md"


class SpinDecayRecompute(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", DOC.read_text(encoding="utf-8"))

    def test_script_constants(self):
        self.assertIn("for thr in (0.1, 1.0, 5.0):", self.script)
        self.assertIn("tt >= (t[-1] - 2.0)", self.script)
        self.assertIn("abs(vals[i]) > 1.0", self.script)
        self.assertIn("within 0.05 s", self.script)
        self.assertIn("28 cols, spin0..spin5", self.script)

    def test_decay_fraction_recompute(self):
        # Audit tau_fit median 0.082 s: after 0.13 s (max episode)
        # an unforced spin decays to exp(-0.13/0.082) ~ 20%.
        self.assertAlmostEqual(math.exp(-0.13 / 0.082), 0.205,
                               delta=0.01)
        self.assertIn("0.082 s |", self.flat)
        self.assertIn("episodes ≤0.13 s", self.flat)
        # After the final-2s residual window start, decay is total:
        self.assertLess(math.exp(-2.0 / 0.082), 1e-9)
        self.assertIn("residual RMS ≤0.38", self.flat)

    def test_column_count_divergence(self):
        # Divergence pinned: script docstring says 28 cols, audit
        # raw logs carry 32.
        self.assertIn("32-col", self.flat)


if __name__ == "__main__":
    unittest.main()
