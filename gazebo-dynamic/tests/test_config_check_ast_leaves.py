"""config_check.py AST leaves vs CONTROL.md anchors parity (#3528)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LEAF_COUNT = 826
LEAF_TYPES = {'Add': 1, 'And': 4, 'BitOr': 3, 'Constant': 231, 'Div': 6, 'Eq': 6, 'Gt': 2, 'In': 2, 'Is': 3, 'IsNot': 2, 'Load': 487, 'LtE': 3, 'Not': 4, 'Or': 6, 'Store': 51, 'Sub': 2, 'alias': 10, 'arg': 3}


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
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
