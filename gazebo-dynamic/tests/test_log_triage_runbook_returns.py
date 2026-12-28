"""log_triage.py return annotations vs RUNBOOK.md (#1448).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"


def returns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: ast.unparse(n.returns) if n.returns else None
            for n in tree.body if isinstance(n, ast.FunctionDef)}


class LogTriageReturns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rets = returns()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_returns_exact(self):
        self.assertEqual(self.rets, {
            "_parse_finite": "float", "_runs": "list[int]",
            "triage_result_json": "None",
            "triage_control_log": "None",
            "classify": "SeedTriage", "triage_seed": "SeedTriage",
            "render_text": "str", "self_test": "int",
            "parse_seeds": "list[int]", "main": "int", "_write_fixture": "None"})

    def test_all_annotated(self):
        self.assertNotIn(None, self.rets.values())

    def test_absent_from_runbook(self):
        for name in ("SeedTriage", "list[int]", "log_triage"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
