"""Parity: pid_compare.py AST-depth count/roots vs PID.md ast-depth anchors (#3499).

Stdlib only; AST/text parse, never imports/executes target code, no sim.
Module root depth 0, every ast.AST node counted once (Python 3.12).
Bench analytic layer; PD seed 42 not claimed.
"""
import ast, collections, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "pid_compare.py")
DOC = os.path.join(ROOT, "PID.md")
TOTAL = 1606
MAX_DEPTH = 14
HISTOGRAM = {0: 1, 1: 13, 2: 66, 3: 128, 4: 213, 5: 297, 6: 280, 7: 220, 8: 158, 9: 104, 10: 57, 11: 33, 12: 21, 13: 11, 14: 4}
DEEPEST = {'Store': 4}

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

class TestPidCompareAstDepth(unittest.TestCase):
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
        # Code-only divergence pinned: PID.md documents no ast-depth stats.
        low = self.doc.lower()
        for anchor in ("ast-depth", "ast_depth", "ast depth", "depth"):
            self.assertEqual(low.count(anchor), 0, anchor)

    def test_documented_anchors_kept(self):
        self.assertIn("kp=8, kd=0.55, ki=1.2", self.doc)
        self.assertIn("integral clamp \u00b10.03", self.doc)
        self.assertIn("hard cap 1.40", self.doc)

if __name__ == "__main__":
    unittest.main()
