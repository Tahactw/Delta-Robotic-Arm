"""log_triage.py function parameters vs RUNBOOK.md anchors (#1352).

Static only: AST/text, target never imported/executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"


def signatures():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sigs = {}
    for n in tree.body:
        if isinstance(n, ast.FunctionDef):
            sigs[n.name] = [a.arg for a in n.args.args]
    return sigs


class LogTriageParams(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sigs = signatures()
        cls.flat = re.sub(r"\s+", " ",
                          RUNBOOK.read_text(encoding="utf-8"))

    def test_signatures_exact(self):
        self.assertEqual(self.sigs["triage_seed"],
                         ["results_dir", "seed", "thresholds"])
        self.assertEqual(self.sigs["triage_control_log"],
                         ["path", "triage", "thresholds"])
        self.assertEqual(self.sigs["classify"],
                         ["triage", "thresholds"])
        self.assertEqual(self.sigs["parse_seeds"], ["raw"])
        self.assertEqual(self.sigs["main"], ["argv"])

    def test_runbook_parameter_anchors(self):
        self.assertIn("SEED=7, CUBES=6, BELT=0.10", self.flat)
        self.assertIn("seeds ‏7 و42 الاتنين 6/6 verified", self.flat)

    def test_param_names_absent_from_runbook(self):
        for name in ("results_dir", "thresholds", "triage"):
            self.assertNotIn(name, self.flat)


if __name__ == "__main__":
    unittest.main()
