"""hw_interface_check.py AST branches vs HARDWARE_INTERFACE.md anchors parity (#3587)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BRANCH_COUNT = 406
MAX_FANOUT = 20
FANOUT_HISTOGRAM = {1: 200, 2: 131, 3: 64, 4: 2, 5: 3, 6: 1, 7: 1, 8: 1, 9: 1, 10: 1, 20: 1}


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
