"""docs_path_check.py for loops vs DOCS_AUDIT.md anchors parity (#2473)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FOR_TARGETS = ['tok', 'rel', 'doc', 'rel']


def for_targets(script):
    return [ast.unparse(n.target)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, (ast.For, ast.AsyncFor))]


def errors(script, doc):
    errs = []
    if for_targets(script) != FOR_TARGETS:
        errs.append(f"for targets drifted: {for_targets(script)}")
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
        self.assertTrue(errors(self.s + "\nfor q in []:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
