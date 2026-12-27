"""Static parity: pid_compare.py decorator names vs PID.md anchors. AST/text only."""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC=(ROOT/"scripts/pid_compare.py").read_text(encoding="utf-8"); DOC=(ROOT/"PID.md").read_text(encoding="utf-8"); TREE=ast.parse(SRC)
def decs(): return [(n.name,ast.unparse(d)) for n in ast.walk(TREE) if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)) for d in n.decorator_list]
class T(unittest.TestCase):
    def test_decorator_set_empty(self): self.assertEqual(decs(),[])
    def test_no_decorator_syntax(self): self.assertEqual(re.findall(r"(?m)^\s*@[A-Za-z_]",SRC),[])
    def test_doc_no_decorator_anchors(self): self.assertEqual(re.findall(r"@[A-Za-z_][\w.]*",DOC),[])
    def test_empty_empty_parity(self): self.assertEqual(decs(),[]); self.assertNotIn("decorator",DOC)
    def test_bench_anchors_unchanged(self):
        for a in ("kp=8, kd=0.55, ki=1.2","integral clamp ±0.03","hard cap 1.40 N·m","PD seed 42 | interrupted by VM restart, not claimed"): self.assertIn(a,DOC)
if __name__=="__main__": unittest.main()
