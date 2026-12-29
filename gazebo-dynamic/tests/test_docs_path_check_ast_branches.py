"""docs_path_check.py AST branches vs DOCS_AUDIT.md anchors parity (#3586)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BRANCH_COUNT = 204
MAX_FANOUT = 10
FANOUT_HISTOGRAM = {1: 101, 2: 64, 3: 30, 4: 3, 5: 4, 8: 1, 10: 1}


def fanouts(script):
    return [len(list(ast.iter_child_nodes(node)))
            for node in ast.walk(ast.parse(script))
            if list(ast.iter_child_nodes(node))]


def errors(script, doc):
    errs = []
    vals = fanouts(script)
    if len(vals) != BRANCH_COUNT:
        errs.append(f"AST branch count drifted: {len(vals)}")
    if max(vals) != MAX_FANOUT:
        errs.append("AST max fanout drifted; update pin deliberately")
    if dict(sorted(Counter(vals).items())) != FANOUT_HISTOGRAM:
        errs.append("AST fanout histogram drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
