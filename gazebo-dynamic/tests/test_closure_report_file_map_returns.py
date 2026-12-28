"""closure_report.py return annotations vs FILE_MAP.md (#1450).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def returns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: ast.unparse(n.returns) if n.returns else None
            for n in tree.body if isinstance(n, ast.FunctionDef)}


class ClosureReturns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rets = returns()
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_returns_exact(self):
        self.assertEqual(self.rets, {
            "percentile": "float", "summarize": "dict",
            "seed_label": "str", "read_closure": "list[float]",
            "file_digest": "str", "report": "int",
            "self_test": "int", "default_paths": "list[str]",
            "main": "int"})

    def test_all_annotated(self):
        self.assertNotIn(None, self.rets.values())

    def test_absent_from_file_map(self):
        for name in ("list[float]", "closure_report", "percentile"):
            self.assertNotIn(name, self.file_map)


if __name__ == "__main__":
    unittest.main()
