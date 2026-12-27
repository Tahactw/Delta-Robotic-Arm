"""Static parity: sweep.py return annotations vs THROUGHPUT.md (issue #1445).
AST/text only; target code is never imported or executed. Analytic vs
measured layers stay separate: measured anchors are Dash's gate record.
"""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts/sweep.py").read_text()
DOC = (ROOT / "THROUGHPUT.md").read_text()
FUNCS = {n.name: n for n in ast.parse(SRC).body if isinstance(n, ast.FunctionDef)}
def ann(n): return ast.unparse(n.returns) if n.returns else None
def rets(n): return [ast.unparse(x.value) if x.value else None for x in ast.walk(n) if isinstance(x, ast.Return)]

class TestSweepReturnAnnotations(unittest.TestCase):
    def test_exact_functions_all_unannotated(self):
        self.assertEqual(list(FUNCS), ["write_csv","analytic","preflight_point","run_point","gazebo","main"])
        self.assertEqual({k: ann(v) for k, v in FUNCS.items()}, {k: None for k in FUNCS})
    def test_return_expressions_exact(self):
        self.assertEqual(rets(FUNCS["write_csv"]), [])
        self.assertEqual(rets(FUNCS["analytic"]), ["0"])
        self.assertEqual(rets(FUNCS["preflight_point"]), ["reasons"])
        self.assertEqual(rets(FUNCS["run_point"]), ["row", "row"])
        self.assertEqual(rets(FUNCS["gazebo"]), ["0"])
        self.assertEqual(rets(FUNCS["main"]), ["analytic(args.out) if args.analytic else gazebo(args)"])
    def test_doc_has_no_return_anchors(self):
        self.assertNotIn("->", DOC)
        self.assertIsNone(re.search(r"\breturn\b", DOC, re.I))
        for name in FUNCS: self.assertNotIn(f"{name}(", DOC.replace("sweep.py", ""))
    def test_divergence_inferred_returns_unpinned_in_doc(self):
        # row/reasons/int exit codes are inferred from bodies only:
        # neither annotated in code nor anchored in THROUGHPUT.md.
        for token in ["reasons", "row"]:
            self.assertIn(token, SRC); self.assertNotIn(f"`{token}`", DOC)
    def test_measured_anchors_kept_separate(self):
        for a in ["12/12", "cycle 10.36 s/cube", "saturation 0.79%", "13.0 cubes/min"]:
            self.assertIn(a, DOC)
        self.assertIn("withdrawn", DOC)
if __name__ == "__main__": unittest.main()
