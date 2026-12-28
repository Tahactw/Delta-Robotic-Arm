"""docs_path_check.py generator expressions vs DOCS_AUDIT.md anchors parity (#2923)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
GENERATORS = []


def generators(script):
    return [(ast.unparse(n.elt),
             [ast.unparse(g.target) for g in n.generators])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.GeneratorExp)]


def errors(script, doc):
    errs = []
    if generators(script) != GENERATORS:
        errs.append(f"generators drifted: {generators(script)}")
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
        self.assertTrue(errors(self.s + "\nq = sum(x for x in y)\n", self.d))


if __name__ == "__main__":
    unittest.main()
