"""config_check.py AST depth vs CONTROL.md anchors parity (#3498)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
MAX_DEPTH = 13
NODE_COUNT = 1821
DEPTH_HISTOGRAM = {0: 1, 1: 23, 2: 100, 3: 180, 4: 335, 5: 341, 6: 304, 7: 246, 8: 170, 9: 90, 10: 21, 11: 9, 12: 1}


def max_depth(node):
    children = list(ast.iter_child_nodes(node))
    return 1 if not children else 1 + max(max_depth(c) for c in children)


def depth_histogram(script):
    depths = []

    def walk(node, depth):
        depths.append(depth)
        for child in ast.iter_child_nodes(node):
            walk(child, depth + 1)

    walk(ast.parse(script), 0)
    return dict(sorted(Counter(depths).items())), len(depths)


def errors(script, doc):
    errs = []
    if max_depth(ast.parse(script)) != MAX_DEPTH:
        errs.append("AST max depth drifted; update pin deliberately")
    hist, nodes = depth_histogram(script)
    if nodes != NODE_COUNT or hist != DEPTH_HISTOGRAM:
        errs.append("AST depth histogram drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = ((((1))))\n", self.d))


if __name__ == "__main__":
    unittest.main()
