"""seed_gate.py seed/metric anchors vs RUNBOOK.md gate anchors (#1132).

Static only: AST/text, target never imported/executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "seed_gate.py"
RUNBOOK = GD / "RUNBOOK.md"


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


class SeedGateRunbookParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree, cls.consts = constants()
        cls.flat = re.sub(r"\s+", " ",
                          RUNBOOK.read_text(encoding="utf-8"))

    def test_seeds_and_success_criterion_agree(self):
        self.assertEqual(self.consts["DEFAULT_SEEDS"], (7, 42))
        self.assertEqual(self.consts["DEFAULT_MIN_PICK_SUCCESS_PCT"],
                         100.0)
        self.assertIn("معايير النجاح: 6/6 verified", self.flat)
        self.assertIn("verified == 6", self.flat)
        self.assertIn("seeds ‏7 و42 الاتنين 6/6 verified", self.flat)
        self.assertIn("results/run_result_seed7.json", self.flat)
        self.assertIn("results/run_result_seed42.json", self.flat)
        self.assertIn("control_log_seed7.csv", self.flat)
        self.assertIn("control_log_seed42.csv", self.flat)

    def test_metric_thresholds(self):
        self.assertEqual(self.consts["DEFAULT_CAP"], 1.40)
        self.assertEqual(self.consts["DEFAULT_MAX_CLOSURE_MEAN_MM"], 0.5)
        self.assertEqual(self.consts["DEFAULT_MAX_CLOSURE_MAX_MM"], 5.0)
        self.assertEqual(self.consts["DEFAULT_MAX_SATURATION_PCT"], 5.0)
        self.assertIn("تشبّع عزم ≈1% من العينات", self.flat)

    def test_runbook_defaults_divergence(self):
        # RUNBOOK run defaults SEED=7/CUBES=6/BELT=0.10 are run
        # inputs; seed_gate thresholds are result gates, not inputs.
        self.assertIn("SEED=7, CUBES=6, BELT=0.10", self.flat)
        doc = ast.get_docstring(self.tree) or ""
        self.assertIn("missing seeded file is a data error", doc)


if __name__ == "__main__":
    unittest.main()
