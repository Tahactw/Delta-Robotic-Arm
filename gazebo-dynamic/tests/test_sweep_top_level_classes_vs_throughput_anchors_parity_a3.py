"""Static parity: sweep.py top-level classes/bases vs THROUGHPUT.md anchors. AST/text only."""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC=(ROOT/"scripts/sweep.py").read_text(encoding="utf-8"); DOC=(ROOT/"THROUGHPUT.md").read_text(encoding="utf-8"); TREE=ast.parse(SRC)
def classes(): return [(n.name,[ast.unparse(b) for b in n.bases]) for n in TREE.body if isinstance(n,ast.ClassDef)]
class T(unittest.TestCase):
    def test_top_level_class_set_empty(self): self.assertEqual(classes(),[])
    def test_no_class_anywhere(self): self.assertEqual([n.name for n in ast.walk(TREE) if isinstance(n,ast.ClassDef)],[])
    def test_doc_no_class_anchors(self):
        self.assertEqual(re.findall(r"\bclass\b",DOC),[]); self.assertNotIn("dataclass",DOC)
    def test_empty_empty_parity(self):
        # Neither side names a sweep class: empty/empty parity, pinned exactly.
        self.assertEqual(classes(),[]); self.assertNotIn("sweep.py class",DOC)
    def test_measured_anchors_unchanged(self):
        for a in ("MEASURED-VERIFIED 12/12","cycle 10.36 s/cube","saturation 0.79%","13.0 cubes/min claim are withdrawn"): self.assertIn(a,DOC)
if __name__=="__main__": unittest.main()
