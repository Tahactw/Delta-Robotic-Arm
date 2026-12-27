"""Static parity: seed_gate.py top-level classes/bases vs RUNBOOK.md anchors. AST/text only."""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC=(ROOT/"scripts/seed_gate.py").read_text(encoding="utf-8"); DOC=(ROOT/"RUNBOOK.md").read_text(encoding="utf-8"); TREE=ast.parse(SRC)
def classes(): return [(n.name,[ast.unparse(b) for b in n.bases]) for n in TREE.body if isinstance(n,ast.ClassDef)]
class T(unittest.TestCase):
    def test_top_level_classes_exact(self):
        self.assertEqual(classes(),[("DataError",["Exception"]),("SeedResult",[]),("Thresholds",[])])
    def test_no_nested_classes(self):
        self.assertEqual([n.name for n in ast.walk(TREE) if isinstance(n,ast.ClassDef)],["DataError","SeedResult","Thresholds"])
    def test_doc_no_class_anchors(self):
        for a in ("DataError","SeedResult","Thresholds","dataclass","seed_gate"): self.assertNotIn(a,DOC)
        self.assertEqual(re.findall(r"\bclass\b",DOC),[])
    def test_divergence_classes_code_only(self):
        # Classes exist only in code; RUNBOOK anchors values/criteria, not class names.
        self.assertIn("class DataError(Exception):",SRC); self.assertNotIn("Exception",DOC)
    def test_value_anchors_unchanged(self):
        self.assertIn("1.40 N·m",DOC); self.assertIn("6/6 verified",DOC)
if __name__=="__main__": unittest.main()
