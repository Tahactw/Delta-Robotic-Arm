"""closure_report.py imported modules vs FILE_MAP.md (#1413).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def top_level_imports():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    mods = set()
    for n in tree.body:
        if isinstance(n, ast.Import):
            mods.update(a.name.split(".")[0] for a in n.names)
        if isinstance(n, ast.ImportFrom) and n.module:
            mods.add(n.module.split(".")[0])
    return mods


class ClosureImports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mods = top_level_imports()
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_imports_exact(self):
        self.assertEqual(self.mods, {
            "__future__", "argparse", "csv", "glob", "hashlib",
            "math", "os", "re", "sys"})

    def test_no_from_imports_beyond_future(self):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        froms = [n.module for n in tree.body
                 if isinstance(n, ast.ImportFrom)]
        self.assertEqual(froms, ["__future__"])

    def test_absent_from_file_map(self):
        for name in ("argparse", "hashlib", "closure_report"):
            self.assertNotIn(name, self.file_map)


if __name__ == "__main__":
    unittest.main()
