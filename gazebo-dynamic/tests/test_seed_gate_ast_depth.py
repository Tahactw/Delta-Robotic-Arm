"""Parity: seed_gate.py AST-depth count/roots vs RUNBOOK.md ast-depth anchors (#3500).

Stdlib only; AST/text parse, never imports/executes target code, no sim.
Module root depth 0, every ast.AST node counted once (Python 3.12).
Cap 1.40 / 6/6 gate anchors kept.
"""
import ast, collections, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "seed_gate.py")
DOC = os.path.join(ROOT, "RUNBOOK.md")
TOTAL = 3025
MAX_DEPTH = 12
HISTOGRAM = {0: 1, 1: 35, 2: 180, 3: 331, 4: 572, 5: 615, 6: 493, 7: 343, 8: 244, 9: 131, 10: 54, 11: 25, 12: 1}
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

class TestSeedGateAstDepth(unittest.TestCase):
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
        # Code-only divergence pinned: RUNBOOK.md documents no ast-depth stats.
        low = self.doc.lower()
        for anchor in ("ast-depth", "ast_depth", "ast depth", "depth"):
            self.assertEqual(low.count(anchor), 0, anchor)

    def test_documented_anchors_kept(self):
        self.assertIn("6/6 verified", self.doc)
        self.assertIn("1.40", self.doc)
        self.assertNotIn("seed_gate", self.doc)

if __name__ == "__main__":
    unittest.main()
