"""closure_report.py parameter annotations vs FILE_MAP.md (#1480).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def param_types():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: {
        a.arg: ast.unparse(a.annotation) if a.annotation else None
        for a in n.args.args}
        for n in tree.body if isinstance(n, ast.FunctionDef)}


class ClosureParamTypes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.types = param_types()
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_key_signatures(self):
        self.assertEqual(self.types["report"], {
            "paths": "list[str]", "warn_mm": "float",
            "fail_mm": "float"})
        self.assertEqual(self.types["main"],
                         {"argv": "list[str] | None"})
        self.assertEqual(self.types["percentile"],
                         {"values": "list[float]", "pct": "float"})

    def test_all_annotated(self):
        for fn, params in self.types.items():
            for name, ann in params.items():
                self.assertIsNotNone(ann, f"{fn}.{name}")

    def test_absent_from_file_map(self):
        for name in ("list[float]", "closure_report", "warn_mm"):
            self.assertNotIn(name, self.file_map)


if __name__ == "__main__":
    unittest.main()
