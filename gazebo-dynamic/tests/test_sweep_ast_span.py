"""Static AST-span parity for sweep.py vs THROUGHPUT.md (Refs #3651). No import/execution, no sim. measured 12/12, cycle 10.36, saturation 0.79%, withdrawn 13.0 kept as Dash gate record, not re-measured."""
import ast, collections, pathlib, statistics, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts" / "sweep.py").read_text(encoding="utf-8")
DOC = (ROOT / "THROUGHPUT.md").read_text(encoding="utf-8")
NODES = list(ast.walk(ast.parse(SRC)))
SPANS = [(x.end_lineno - x.lineno + 1, type(x).__name__) for x in NODES
         if getattr(x, "lineno", None) is not None and getattr(x, "end_lineno", None) is not None]
VALS = [s for s, _ in SPANS]
class TestAstSpan(unittest.TestCase):
    def test_total_positioned_unpositioned(self):
        self.assertEqual(len(NODES), 1387); self.assertEqual(len(VALS), 928)
        self.assertEqual(len(NODES) - len(VALS), 459)
    def test_distinct_sum_max_median(self):
        self.assertEqual(len(set(VALS)), 15); self.assertEqual(sum(VALS), 1405)
        self.assertEqual(max(VALS), 63); self.assertEqual(statistics.median(VALS), 1.0)
    def test_buckets(self):
        got = [sum(v == 1 for v in VALS), sum(2 <= v <= 5 for v in VALS),
               sum(6 <= v <= 20 for v in VALS), sum(21 <= v <= 100 for v in VALS),
               sum(v > 100 for v in VALS)]
        self.assertEqual(got, [843, 64, 14, 7, 0])
    def test_max_span_types(self):
        c = collections.Counter(t for s, t in SPANS if s == 63)
        self.assertEqual(dict(c), {"FunctionDef": 1})
    def test_doc_parity(self):
        low = DOC.lower()
        for a in ("ast-span", "ast_span", "ast span", "line-span", "span"):
            self.assertEqual(low.count(a), 0, a)  # code-only divergence pinned
        for a in ['12/12 verified', 'cycle 10.36', 'saturation 0.79%', '13.0 cubes/min claim are withdrawn']:
            self.assertIn(a, DOC)
if __name__ == "__main__":
    unittest.main()
