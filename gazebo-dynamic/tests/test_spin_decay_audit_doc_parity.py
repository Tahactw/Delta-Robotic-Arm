"""spin_decay.py constants vs FOREARM_SPIN_AUDIT.md anchors (#1018).

Static only: AST/text, target never imported/executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "spin_decay.py"
DOC = GD / "FOREARM_SPIN_AUDIT.md"


class SpinDecayAuditParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.script)
        cls.doc = DOC.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", cls.doc)

    def test_episode_and_fraction_thresholds(self):
        doc = re.sub(r"\s+", " ", ast.get_docstring(self.tree) or "")
        self.assertIn("episodes |spin|>1 rad/s", doc)
        self.assertIn("for thr in (0.1, 1.0, 5.0):", self.script)
        self.assertIn("merged across gaps <0.05 s (#109 C)",
                      self.script)
        self.assertIn("tt >= (t[-1] - 2.0)", self.script)
        self.assertIn("episodes ≤0.13 s above 1 rad/s", self.flat)
        self.assertIn("residual RMS ≤0.38 rad/s", self.flat)

    def test_tau_and_columns(self):
        self.assertIn('"tau_median"', self.script)
        self.assertIn("rod_twist_max_deg", self.script)
        self.assertIn("cube_lat_mm", self.script)
        self.assertIn("tau_fit med", self.flat)
        self.assertIn("0.082 s", self.flat)

    def test_column_count_divergence_pinned(self):
        # Divergence: spin_decay docstring still says 28 cols, audit
        # measured section says raw 32-col logs.
        doc = re.sub(r"\s+", " ", ast.get_docstring(self.tree) or "")
        self.assertIn("28 cols, spin0..spin5", doc)
        self.assertIn("raw 32-col logs saved, `spin_decay.py`",
                      self.flat)


if __name__ == "__main__":
    unittest.main()
