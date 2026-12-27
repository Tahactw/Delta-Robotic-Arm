"""log_triage.py imported modules vs RUNBOOK.md anchors (#1411).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"


def top_level_imports():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    mods = set()
    for n in tree.body:
        if isinstance(n, ast.Import):
            mods.update(a.name.split(".")[0] for a in n.names)
        if isinstance(n, ast.ImportFrom) and n.module:
            mods.add(n.module.split(".")[0])
    return mods


class LogTriageImports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mods = top_level_imports()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_imports_exact(self):
        self.assertEqual(self.mods, {
            "__future__", "argparse", "csv", "json", "math",
            "statistics", "sys", "tempfile", "dataclasses",
            "pathlib", "typing"})

    def test_stdlib_only(self):
        self.assertTrue(self.mods <= {
            "__future__", "argparse", "csv", "json", "math",
            "statistics", "sys", "tempfile", "dataclasses",
            "pathlib", "typing"})

    def test_absent_from_runbook(self):
        for name in ("argparse", "statistics", "tempfile",
                     "dataclasses", "log_triage"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
