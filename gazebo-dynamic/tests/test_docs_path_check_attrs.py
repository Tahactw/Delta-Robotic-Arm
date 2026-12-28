"""docs_path_check.py attribute accesses vs DOCS_AUDIT.md anchors parity (#2623)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
ATTRS = ['compile', 'compile', 'compile', 'findall', 'parents', 'exit', 'strip', 'read_text', 'search', 'argv', 'startswith', 'search', 'endswith', 'append', 'startswith', 'append', 'resolve', 'exists', 'exists', 'parent']


def attrs(script):
    return [n.attr
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Attribute)]


def errors(script, doc):
    errs = []
    if attrs(script) != ATTRS:
        errs.append(f"attrs drifted: {attrs(script)}")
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
        self.assertTrue(errors(self.s + "\nq.x\n", self.d))


if __name__ == "__main__":
    unittest.main()
