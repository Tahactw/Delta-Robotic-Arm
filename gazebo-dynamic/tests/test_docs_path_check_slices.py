"""docs_path_check.py slices vs DOCS_AUDIT.md anchors parity (#2082)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SLICES = [('1', None, None), ('2', None, None)]


def slices(script):
    return [(ast.unparse(n.lower) if n.lower else None,
             ast.unparse(n.upper) if n.upper else None,
             ast.unparse(n.step) if n.step else None)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Slice)]


def errors(script, doc):
    errs = []
    if slices(script) != SLICES:
        errs.append(f"slices drifted: {slices(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q[1:]\n", self.d))


if __name__ == "__main__":
    unittest.main()
