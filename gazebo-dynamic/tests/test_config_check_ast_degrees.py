"""config_check.py AST node degrees vs CONTROL.md anchors parity (#3768)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DEGREE_COUNT = 1821
TOP_DEGREES = [('FunctionDef', 27), ('Module', 23), ('FunctionDef', 17), ('Dict', 9), ('Dict', 9), ('Dict', 9), ('Dict', 9), ('FunctionDef', 9)]
DEGREE_HISTOGRAM = {1: 826, 2: 555, 3: 239, 4: 125, 5: 46, 6: 14, 7: 4, 8: 3, 9: 6, 17: 1, 23: 1, 27: 1}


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
