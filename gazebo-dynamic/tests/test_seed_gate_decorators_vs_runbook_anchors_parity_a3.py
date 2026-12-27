"""Static parity: seed_gate.py decorator names vs RUNBOOK.md anchors. AST/text only."""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC=(ROOT/"scripts/seed_gate.py").read_text(encoding="utf-8"); DOC=(ROOT/"RUNBOOK.md").read_text(encoding="utf-8"); TREE=ast.parse(SRC)
def decs(): return [(n.name,ast.unparse(d)) for n in ast.walk(TREE) if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)) for d in n.decorator_list]
class T(unittest.TestCase):
    def test_decorators_exact(self):
        self.assertEqual(decs(),[("SeedResult","dataclass"),("Thresholds","dataclass"),("passed","property")])
    def test_decorator_names_exact(self): self.assertEqual(sorted(d for _,d in decs()),["dataclass","dataclass","property"])
    def test_doc_no_decorator_anchors(self):
        self.assertEqual(re.findall(r"@[A-Za-z_][\w.]*",DOC),[])
        for a in ("dataclass","property","seed_gate"): self.assertNotIn(a,DOC)
    def test_divergence_decorators_code_only(self):
        self.assertIn("@dataclass",SRC); self.assertIn("@property",SRC); self.assertNotIn("@dataclass",DOC)
    def test_value_anchors_unchanged(self):
        self.assertIn("1.40 N·m",DOC); self.assertIn("6/6 verified",DOC)
if __name__=="__main__": unittest.main()
