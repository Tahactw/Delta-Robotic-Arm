"""closure_report.py module constants vs FILE_MAP.md (#1510).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.targets[0].id: ast.unparse(n.value)
            for n in tree.body
            if isinstance(n, ast.Assign)
            and isinstance(n.targets[0], ast.Name)}


class ClosureConstants(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_names_exact(self):
        self.assertEqual(self.consts, {"COLUMN": "'closure_mm'"})

    def test_column_anchor(self):
        self.assertIn("closure_mm", self.file_map)

    def test_absent_from_file_map(self):
        for name in ("COLUMN", "closure_report"):
            self.assertNotIn(name, self.file_map)


if __name__ == "__main__":
    unittest.main()
