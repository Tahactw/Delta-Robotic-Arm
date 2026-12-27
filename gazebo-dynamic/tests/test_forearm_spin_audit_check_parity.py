"""FOREARM_SPIN_AUDIT.md vs spin_check.py thresholds parity (#986).

Static only: AST/text, target never imported/executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DOC = GD / "FOREARM_SPIN_AUDIT.md"
SCRIPT = GD / "scripts" / "spin_check.py"


def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            try:
                consts[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
    return tree, consts


class SpinAuditCheckParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree, cls.consts = constants()
        cls.doc = DOC.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", cls.doc)

    def test_proposed_thresholds_exact(self):
        self.assertEqual(self.consts["PROPOSED"],
                         {"tau_fit_s": (0.05, 0.2), "episode_max_s": 1.0,
                          "peak_rad_s": 20.0,
                          "residual_rms_rad_s": 0.1})
        # Audit states the same proposed set and its status.
        self.assertIn("thresholds in #109 are PROPOSED pending "
                      "Dash/Remy, not gates", self.flat)
        self.assertIn("#109 proposed thresholds (tau 0.05–0.2 s, "
                      "peak ≤20, episode ≤1 s) are met", self.flat)
        self.assertIn("residual ≤0.1 rad/s proposed is not met "
                      "(0.25–0.38)", self.flat)

    def test_header_and_spin_columns(self):
        header = self.consts["EXPECTED_HEADER"]
        self.assertEqual(len(header), 32)
        self.assertEqual(header[-6:], [f"spin{i}" for i in range(6)])
        self.assertIn("spin0..spin5", self.flat)
        self.assertIn("32-col logs", self.flat)

    def test_measured_anchors_within_proposed(self):
        # Audit measured tau_fit medians sit inside proposed 0.05-0.2 s
        # and episodes under the 1 s proposed bound.
        self.assertIn("episodes ≤0.13 s above 1 rad/s", self.flat)
        self.assertIn("residual RMS ≤0.38 rad/s", self.flat)
        for tau in ("0.082 s", "0.112 s", "0.075 s", "0.084 s"):
            self.assertIn(tau, self.flat)
            self.assertTrue(0.05 <= float(tau.split()[0]) <= 0.2)


if __name__ == "__main__":
    unittest.main()
