"""hw_interface_check.py AST leaves vs HARDWARE_INTERFACE.md anchors parity (#3527)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LEAF_COUNT = 332
LEAF_TYPES = {'Add': 1, 'And': 1, 'Constant': 86, 'Dict': 6, 'Div': 3, 'Eq': 1, 'In': 1, 'IsNot': 2, 'Load': 171, 'Lt': 1, 'Not': 5, 'NotEq': 6, 'NotIn': 3, 'Or': 3, 'Store': 31, 'Sub': 1, 'USub': 1, 'alias': 4, 'arg': 4, 'arguments': 1}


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
    if "hw_interface_check" not in doc:
        errs.append("HARDWARE_INTERFACE.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.d = (GD / "HARDWARE_INTERFACE.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
