"""validate_world.py imported modules vs RUNBOOK.md (#1412).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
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


class ValidateWorldImports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mods = top_level_imports()
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_imports_exact(self):
        self.assertEqual(self.mods, {
            "__future__", "argparse", "glob", "json", "math", "os",
            "re", "sys", "xml", "collections", "dataclasses",
            "pathlib", "typing", "urllib"})

    def test_aliases_pinned(self):
        self.assertIn("import glob as glob_module\n", self.script)
        self.assertIn("import xml.etree.ElementTree as ET\n",
                      self.script)

    def test_absent_from_runbook(self):
        for name in ("argparse", "urllib", "dataclasses",
                     "validate_world"):
            self.assertNotIn(name, self.runbook)
        self.assertIn("gz sdf -k worlds/pickplace.sdf", self.runbook)


if __name__ == "__main__":
    unittest.main()
