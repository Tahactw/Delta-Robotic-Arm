"""log_triage.py module constants vs RUNBOOK.md anchors (#1508).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"


def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(
                n.targets[0], ast.Name):
            out[n.targets[0].id] = ast.unparse(n.value)
    return out


class LogTriageConstants(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_names_exact(self):
        self.assertEqual(set(self.consts), {
            "DEFAULT_TORQUE_CAP", "DEFAULT_CLOSURE_WARN_MM",
            "DEFAULT_CLOSURE_FAIL_MM", "DEFAULT_BURST_ROWS",
            "DEFAULT_MAX_SATURATION_PCT",
            "DEFAULT_STALE_GAP_FACTOR", "TORQUE_COLUMNS",
            "FROZEN_COLUMNS", "REQUIRED_COLUMNS"})

    def test_values(self):
        self.assertEqual(self.consts["DEFAULT_TORQUE_CAP"], "1.4")
        self.assertEqual(self.consts["TORQUE_COLUMNS"],
                         "('tau0', 'tau1', 'tau2')")

    def test_absent_from_runbook(self):
        for name in ("DEFAULT_TORQUE_CAP", "FROZEN_COLUMNS",
                     "log_triage"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
