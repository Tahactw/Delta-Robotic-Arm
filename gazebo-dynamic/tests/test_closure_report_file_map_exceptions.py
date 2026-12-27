"""closure_report.py raised exceptions vs FILE_MAP.md (#1387).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def raised_and_caught():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    raised, caught = set(), set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Raise) and isinstance(n.exc, ast.Call) \
                and isinstance(n.exc.func, ast.Name):
            raised.add(n.exc.func.id)
        if isinstance(n, ast.ExceptHandler) and n.type is not None:
            for sub in ast.walk(n.type):
                if isinstance(sub, ast.Name):
                    caught.add(sub.id)
    return raised, caught


class ClosureExceptions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raised, cls.caught = raised_and_caught()
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_raised_set_exact(self):
        self.assertEqual(self.raised, {"ValueError"})
        self.assertIn('raise ValueError("percentile of empty data")',
                      self.script)

    def test_caught_set(self):
        self.assertEqual(self.caught, {"OSError", "ValueError"})

    def test_absent_from_file_map(self):
        for name in ("ValueError", "OSError", "closure_report"):
            self.assertNotIn(name, self.file_map)


if __name__ == "__main__":
    unittest.main()
