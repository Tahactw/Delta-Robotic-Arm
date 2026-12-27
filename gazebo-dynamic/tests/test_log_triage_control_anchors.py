"""log_triage.py patterns vs CONTROL.md log anchors parity (#947).

Cross-file parity/divergence pin, AST/text only; triage never runs.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
DOC = GD / "CONTROL.md"
CLASSES = {"missed_pick", "closure_breach", "saturation_burst",
           "stale_rows"}


def script_constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            try:
                consts[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
    return tree, consts


class LogTriageControlParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree, cls.consts = script_constants()
        cls.doc = DOC.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", cls.doc)

    def test_triage_classes_columns_thresholds(self):
        doc = ast.get_docstring(self.tree) or ""
        for cls_name in CLASSES:
            self.assertIn(cls_name, doc)
        self.assertEqual(self.consts["TORQUE_COLUMNS"],
                         ("tau0", "tau1", "tau2"))
        self.assertEqual(self.consts["FROZEN_COLUMNS"],
                         ("q0", "q1", "q2", "tau0", "tau1", "tau2",
                          "px", "py", "pz"))
        self.assertEqual(self.consts["DEFAULT_TORQUE_CAP"], 1.40)
        self.assertEqual(self.consts["DEFAULT_CLOSURE_WARN_MM"], 1.0)
        self.assertEqual(self.consts["DEFAULT_CLOSURE_FAIL_MM"], 3.0)
        self.assertEqual(self.consts["DEFAULT_BURST_ROWS"], 5)
        self.assertEqual(self.consts["DEFAULT_MAX_SATURATION_PCT"], 5.0)
        self.assertEqual(self.consts["DEFAULT_STALE_GAP_FACTOR"], 3.0)

    def test_control_anchors_agree(self):
        self.assertIn("1.40 N·m cap", self.flat)
        self.assertIn("results/control_log_seed7.csv", self.flat)
        self.assertIn("seed42.csv", self.flat)
        self.assertIn("closure mean", self.flat)
        self.assertIn("torque saturation", self.flat)
        self.assertIn("seeds 7 and 42", self.flat)

    def test_divergence_pinned(self):
        # Divergence: CONTROL documents per-phase columns triage does
        # not require, and triage class names/thresholds are not
        # CONTROL anchors (closure max 2.90 mm there vs 3.0 fail here).
        self.assertIn("phase,qdes0..2,track_err_rad, saturated,ff0..2",
                      self.flat)
        for cls_name in CLASSES:
            self.assertNotIn(cls_name, self.doc)
        self.assertIn("max 2.70 / 2.90 mm", self.flat)


if __name__ == "__main__":
    unittest.main()
