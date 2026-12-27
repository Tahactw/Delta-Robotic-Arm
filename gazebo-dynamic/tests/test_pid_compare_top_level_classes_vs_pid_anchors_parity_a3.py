"""Static parity: pid_compare.py top-level classes/bases vs PID.md anchors. AST/text only."""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC=(ROOT/"scripts/pid_compare.py").read_text(encoding="utf-8"); DOC=(ROOT/"PID.md").read_text(encoding="utf-8"); TREE=ast.parse(SRC)
def classes(): return [(n.name,[ast.unparse(b) for b in n.bases]) for n in TREE.body if isinstance(n,ast.ClassDef)]
class T(unittest.TestCase):
    def test_top_level_class_set_empty(self): self.assertEqual(classes(),[])
    def test_no_class_anywhere(self): self.assertEqual([n.name for n in ast.walk(TREE) if isinstance(n,ast.ClassDef)],[])
    def test_doc_no_class_anchors(self):
        self.assertEqual(re.findall(r"\bclass\b",DOC),[]); self.assertNotIn("dataclass",DOC)
    def test_empty_empty_parity(self): self.assertEqual(classes(),[]); self.assertNotIn("pid_compare.py class",DOC)
    def test_bench_anchors_unchanged(self):
        # Bench analytic layer; PD seed 42 not claimed.
        for a in ("kp=8, kd=0.55, ki=1.2","integral clamp ±0.03","hard cap 1.40 N·m","PD seed 42 | interrupted by VM restart, not claimed"): self.assertIn(a,DOC)
if __name__=="__main__": unittest.main()
