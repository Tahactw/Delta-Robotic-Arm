"""log_triage.py default values vs RUNBOOK.md default anchors (#1319).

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


class LogTriageDefaults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ",
                          RUNBOOK.read_text(encoding="utf-8"))

    def test_defaults_exact(self):
        self.assertEqual(self.consts["DEFAULT_TORQUE_CAP"], 1.40)
        self.assertEqual(self.consts["DEFAULT_CLOSURE_WARN_MM"], 1.0)
        self.assertEqual(self.consts["DEFAULT_CLOSURE_FAIL_MM"], 3.0)
        self.assertEqual(self.consts["DEFAULT_BURST_ROWS"], 5)
        self.assertEqual(self.consts["DEFAULT_MAX_SATURATION_PCT"], 5.0)
        self.assertEqual(self.consts["DEFAULT_STALE_GAP_FACTOR"], 3.0)
        self.assertIn('"--seeds", default="7,42"', self.script)
        self.assertIn('nargs="?", default=None', self.script)

    def test_runbook_default_anchors(self):
        self.assertIn("SEED=7, CUBES=6, BELT=0.10", self.flat)
        self.assertIn("seeds ‏7 و42 الاتنين 6/6 verified", self.flat)
        self.assertIn("تشبّع عزم ≈1% من العينات", self.flat)

    def test_saturation_headroom(self):
        # Default 5% gate vs RUNBOOK ~1% reference: 5x headroom.
        self.assertEqual(self.consts["DEFAULT_MAX_SATURATION_PCT"] / 1.0,
                         5.0)


if __name__ == "__main__":
    unittest.main()
