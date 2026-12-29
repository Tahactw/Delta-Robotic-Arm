"""hw_interface_check.py AST node degrees vs HARDWARE_INTERFACE.md anchors parity (#3767)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DEGREE_COUNT = 738
TOP_DEGREES = [('FunctionDef', 21), ('FunctionDef', 10), ('Module', 10), ('Dict', 9), ('FunctionDef', 8), ('JoinedStr', 7), ('JoinedStr', 6), ('List', 6)]
DEGREE_HISTOGRAM = {1: 332, 2: 200, 3: 131, 4: 64, 5: 2, 6: 3, 7: 1, 8: 1, 9: 1, 10: 2, 21: 1}


def node_degrees(script):
    nodes = list(ast.walk(ast.parse(script)))
    has_parent = set()
    for node in nodes:
        for child in ast.iter_child_nodes(node):
            has_parent.add(id(child))
    return sorted(
        ((type(n).__name__,
          len(list(ast.iter_child_nodes(n)))
          + (1 if id(n) in has_parent else 0)) for n in nodes),
        key=lambda x: (-x[1], x[0]))


def errors(script, doc):
    errs = []
    vals = node_degrees(script)
    if len(vals) != DEGREE_COUNT:
        errs.append(f"AST degree count drifted: {len(vals)}")
    if vals[:8] != TOP_DEGREES:
        errs.append("AST top node degrees drifted; update pin deliberately")
    if dict(sorted(Counter(x for _, x in vals).items())) != DEGREE_HISTOGRAM:
        errs.append("AST degree histogram drifted; update pin deliberately")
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
