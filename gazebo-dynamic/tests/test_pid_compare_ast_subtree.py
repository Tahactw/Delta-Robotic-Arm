"""Static AST-subtree parity for pid_compare.py vs PID.md (Refs #3619). No import/execution, no sim."""
import ast, collections, pathlib, statistics, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts" / "pid_compare.py").read_text(encoding="utf-8")
DOC = (ROOT / "PID.md").read_text(encoding="utf-8")
def _sizes():
    out = []
    def sz(node):
        s = 1 + sum(sz(c) for c in ast.iter_child_nodes(node))
        out.append((s, type(node).__name__)); return s
    sz(ast.parse(SRC)); return out
SIZES = _sizes(); VALS = [s for s, _ in SIZES]
class TestAstSubtree(unittest.TestCase):
    def test_total_distinct_sum(self):
        self.assertEqual(len(VALS), 1606); self.assertEqual(len(set(VALS)), 59)
        self.assertEqual(sum(VALS), 11276)
    def test_largest_proper_median(self):
        proper = [s for s in VALS if s < 1606]
        self.assertEqual(max(proper), 638); self.assertEqual(statistics.median(VALS), 2.0)
    def test_buckets(self):
        self.assertEqual([sum(1 for v in VALS if v == k) for k in (1, 2, 3)], [753, 401, 15])
        self.assertEqual([sum(1 for v in VALS if v >= t) for t in (10, 50, 100)], [207, 16, 13])
    def test_largest_proper_types(self):
        c = collections.Counter(t for s, t in SIZES if s == 638)
        self.assertEqual(dict(c), {"FunctionDef": 1})
    def test_doc_parity(self):
        low = DOC.lower()
        for a in ("ast-subtree", "ast_subtree", "ast subtree", "subtree"):
            self.assertEqual(low.count(a), 0, a)  # code-only divergence pinned
        for a in ['kp=8, kd=0.55, ki=1.2', 'integral clamp ±0.03', 'hard cap 1.40']:
            self.assertIn(a, DOC)
if __name__ == "__main__":
    unittest.main()
