"""docs_path_check.py AST leaves vs DOCS_AUDIT.md anchors parity (#3526)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LEAF_COUNT = 166
LEAF_TYPES = {'Add': 1, 'Constant': 33, 'Continue': 2, 'Div': 6, 'Eq': 1, 'In': 2, 'Is': 1, 'Load': 87, 'Not': 1, 'NotIn': 1, 'Or': 4, 'Store': 20, 'alias': 3, 'arg': 4}


def leaf_types(script):
    return [type(node).__name__ for node in ast.walk(ast.parse(script))
            if not list(ast.iter_child_nodes(node))]


def errors(script, doc):
    errs = []
    vals = leaf_types(script)
    if len(vals) != LEAF_COUNT:
        errs.append(f"AST leaf count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != LEAF_TYPES:
        errs.append("AST leaf types drifted; update pin deliberately")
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
