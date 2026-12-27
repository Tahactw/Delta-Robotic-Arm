"""closure_report.py exception handlers vs FILE_MAP.md (#1600).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def handlers():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(
        ast.unparse(n.type) if n.type else "<bare>"
        for n in ast.walk(tree)
        if isinstance(n, ast.ExceptHandler))


class ClosureHandlers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.handlers = handlers()
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_handlers_exact(self):
        self.assertEqual(self.handlers,
                         Counter({"(OSError, ValueError)": 1}))

    def test_no_bare(self):
        self.assertNotIn("<bare>", self.handlers)

    def test_absent_from_file_map(self):
        for name in ("OSError", "closure_report"):
            self.assertNotIn(name, self.file_map)


if __name__ == "__main__":
    unittest.main()
