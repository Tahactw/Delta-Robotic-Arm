"""docs_path_check.py none literals vs DOCS_AUDIT.md anchors parity (#3103)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NONE_COUNT = 2


def none_count(script):
    return sum(1 for n in ast.walk(ast.parse(script))
               if isinstance(n, ast.Constant) and n.value is None)


def errors(script, doc):
    errs = []
    if none_count(script) != NONE_COUNT:
        errs.append(f"none count drifted: {none_count(script)}")
    if "docs_path_check" in doc:
        errs.append("DOCS_AUDIT.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/docs_path_check.py").read_text()
        self.d = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = None\n", self.d))


if __name__ == "__main__":
    unittest.main()
