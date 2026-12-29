"""docs_path_check.py AST node degrees vs DOCS_AUDIT.md anchors parity (#3766)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DEGREE_COUNT = 370
TOP_DEGREES = [('Module', 10), ('FunctionDef', 9), ('BoolOp', 6), ('For', 6), ('For', 6), ('FunctionDef', 6), ('For', 5), ('FunctionDef', 5)]
DEGREE_HISTOGRAM = {1: 166, 2: 101, 3: 64, 4: 30, 5: 3, 6: 4, 9: 1, 10: 1}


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
