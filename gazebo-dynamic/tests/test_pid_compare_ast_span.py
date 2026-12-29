"""Static AST-span parity for pid_compare.py vs PID.md (Refs #3649). No import/execution, no sim. kp=8/kd=0.55/ki=1.2, cap 1.40, clamp 0.03; bench analytic, PD seed 42 not claimed."""
import ast, collections, pathlib, statistics, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts" / "pid_compare.py").read_text(encoding="utf-8")
DOC = (ROOT / "PID.md").read_text(encoding="utf-8")
NODES = list(ast.walk(ast.parse(SRC)))
SPANS = [(x.end_lineno - x.lineno + 1, type(x).__name__) for x in NODES
         if getattr(x, "lineno", None) is not None and getattr(x, "end_lineno", None) is not None]
VALS = [s for s, _ in SPANS]
class TestAstSpan(unittest.TestCase):
    def test_total_positioned_unpositioned(self):
        self.assertEqual(len(NODES), 1606); self.assertEqual(len(VALS), 999)
        self.assertEqual(len(NODES) - len(VALS), 607)
    def test_distinct_sum_max_median(self):
        self.assertEqual(len(set(VALS)), 15); self.assertEqual(sum(VALS), 1356)
        self.assertEqual(max(VALS), 60); self.assertEqual(statistics.median(VALS), 1)
    def test_buckets(self):
        got = [sum(v == 1 for v in VALS), sum(2 <= v <= 5 for v in VALS),
               sum(6 <= v <= 20 for v in VALS), sum(21 <= v <= 100 for v in VALS),
               sum(v > 100 for v in VALS)]
        self.assertEqual(got, [926, 57, 11, 5, 0])
    def test_max_span_types(self):
        c = collections.Counter(t for s, t in SPANS if s == 60)
        self.assertEqual(dict(c), {"FunctionDef": 1})
    def test_doc_parity(self):
        low = DOC.lower()
        for a in ("ast-span", "ast_span", "ast span", "line-span", "span"):
            self.assertEqual(low.count(a), 0, a)  # code-only divergence pinned
        for a in ['kp=8, kd=0.55, ki=1.2', 'integral clamp ±0.03', 'hard cap 1.40']:
            self.assertIn(a, DOC)
if __name__ == "__main__":
    unittest.main()
