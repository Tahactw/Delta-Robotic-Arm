"""closure_report.py top-level classes vs FILE_MAP.md (#1540).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def classes():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: [ast.unparse(b) for b in n.bases]
            for n in tree.body if isinstance(n, ast.ClassDef)}


class ClosureClasses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.classes = classes()
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_classes_empty(self):
        # Current state: no top-level classes at all.
        self.assertEqual(self.classes, {})

    def test_no_class_keyword(self):
        tree = ast.parse(self.script)
        self.assertEqual(
            [n for n in ast.walk(tree)
             if isinstance(n, ast.ClassDef)], [])

    def test_absent_from_file_map(self):
        self.assertNotIn("closure_report", self.file_map)
        self.assertIn("results/control_log_seed7.csv",
                      self.file_map)


if __name__ == "__main__":
    unittest.main()
