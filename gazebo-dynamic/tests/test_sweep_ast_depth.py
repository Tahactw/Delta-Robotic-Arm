"""Parity: sweep.py AST-depth count/roots vs THROUGHPUT.md ast-depth anchors (#3501).

Stdlib only; AST/text parse, never imports/executes target code, no sim.
Module root depth 0, every ast.AST node counted once (Python 3.12).
Measured 12/12, cycle 10.36, saturation 0.79% and withdrawn 13.0 are Dash's gate record, not re-measured here.
"""
import ast, collections, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "sweep.py")
DOC = os.path.join(ROOT, "THROUGHPUT.md")
TOTAL = 1387
MAX_DEPTH = 12
HISTOGRAM = {0: 1, 1: 23, 2: 76, 3: 138, 4: 216, 5: 278, 6: 294, 7: 209, 8: 102, 9: 33, 10: 12, 11: 4, 12: 1}
DEEPEST = {'Load': 1}

def depth_stats(tree):
    hist, deepest = collections.Counter(), collections.Counter()
    stack = [(tree, 0)]
    while stack:
        node, depth = stack.pop()
        hist[depth] += 1
        if depth == MAX_DEPTH:
            deepest[type(node).__name__] += 1
        stack.extend((child, depth + 1)
                     for child in ast.iter_child_nodes(node))
    return hist, deepest

class TestSweepAstDepth(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = open(SCRIPT, encoding="utf-8").read()
        cls.tree = ast.parse(cls.src)
        cls.hist, cls.deepest = depth_stats(cls.tree)
        cls.doc = open(DOC, encoding="utf-8").read()

    def test_total_and_max_depth_exact(self):
        self.assertIsInstance(self.tree, ast.Module)
        self.assertEqual(sum(self.hist.values()), TOTAL)
        self.assertEqual(max(self.hist), MAX_DEPTH)

    def test_depth_histogram_exact(self):
        self.assertEqual(dict(sorted(self.hist.items())), HISTOGRAM)
        self.assertEqual(self.hist[0], 1)  # Module root only

    def test_deepest_node_types_exact(self):
        self.assertEqual(dict(self.deepest), DEEPEST)
        self.assertEqual(sum(self.deepest.values()), HISTOGRAM[MAX_DEPTH])

    def test_no_ast_depth_anchors_documented(self):
        # Code-only divergence pinned: THROUGHPUT.md documents no ast-depth stats.
        low = self.doc.lower()
        for anchor in ("ast-depth", "ast_depth", "ast depth", "depth"):
            self.assertEqual(low.count(anchor), 0, anchor)

    def test_documented_anchors_kept(self):
        self.assertIn("12/12", self.doc)
        self.assertIn("cycle 10.36", self.doc)
        self.assertIn("saturation 0.79%", self.doc)
        self.assertIn("13.0 cubes/min claim are withdrawn", self.doc)

if __name__ == "__main__":
    unittest.main()
