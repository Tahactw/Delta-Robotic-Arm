"""Static parity: sweep.py decorator names vs THROUGHPUT.md anchors. AST/text only."""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC=(ROOT/"scripts/sweep.py").read_text(encoding="utf-8"); DOC=(ROOT/"THROUGHPUT.md").read_text(encoding="utf-8"); TREE=ast.parse(SRC)
def decs(): return [(n.name,ast.unparse(d)) for n in ast.walk(TREE) if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)) for d in n.decorator_list]
class T(unittest.TestCase):
    def test_decorator_set_empty(self): self.assertEqual(decs(),[])
    def test_no_decorator_syntax(self): self.assertEqual(re.findall(r"(?m)^\s*@[A-Za-z_]",SRC),[])
    def test_doc_no_decorator_anchors(self): self.assertEqual(re.findall(r"@[A-Za-z_][\w.]*",DOC),[])
    def test_empty_empty_parity(self): self.assertEqual(decs(),[]); self.assertNotIn("decorator",DOC)
    def test_measured_anchors_unchanged(self):
        for a in ("MEASURED-VERIFIED 12/12","cycle 10.36 s/cube","saturation 0.79%","13.0 cubes/min claim are withdrawn"): self.assertIn(a,DOC)
if __name__=="__main__": unittest.main()
