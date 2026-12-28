"""#1505 sweep.py module-level constant targets vs THROUGHPUT.md anchors (static, no import)."""

import ast, re, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
def assigns(path):
    tree = ast.parse(path.read_text())
    out = []
    for node in tree.body:
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            names = []
            for t in targets:
                if isinstance(t, ast.Name): names.append(t.id)
                elif isinstance(t, (ast.Tuple, ast.List)): names += [e.id for e in t.elts if isinstance(e, ast.Name)]
            out.append((tuple(names), ast.unparse(node.value) if node.value else None, isinstance(node, ast.AnnAssign)))
    return out

SRC = ROOT / "scripts" / "sweep.py"; DOC = ROOT / "THROUGHPUT.md"
class SweepConstantTargetsVsThroughput(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a = assigns(SRC); cls.doc = DOC.read_text()
        cls.flat = [n for names,_,_ in cls.a for n in names]
    def test_exact_module_level_assignment_targets(self):
        self.assertEqual([n for n,_,_ in self.a], [("ROOT",),("BELTS",),("MASSES_G",),("GAPS",)])
        self.assertEqual(self.flat, ["ROOT","BELTS","MASSES_G","GAPS"])
        self.assertTrue(all(n.isupper() for n in self.flat))
        self.assertFalse(any(ann for _,_,ann in self.a))  # no AnnAssign constants
    def test_exact_constant_values(self):
        vals = {n[0]: v for n,v,_ in self.a}
        self.assertEqual(vals["BELTS"], "(0.1, 0.15, 0.2)")
        self.assertEqual(vals["MASSES_G"], "(50, 200, 350, 500)")
        self.assertEqual(vals["GAPS"], "(4.6, 7.57, 9.0, 11.0)")
        self.assertIn("os.path.dirname", vals["ROOT"]); self.assertIn("__file__", vals["ROOT"])
        self.assertEqual(3*4*4, 48)
    def test_constant_names_absent_from_doc_divergence(self):
        for n in self.flat:
            self.assertIsNone(re.search(r"\b"+n+r"\b", self.doc), n)
        # doc uses different env-knob spellings instead
        for knob in ("BELT_SPEED","ARRIVAL_GAP_S","CUBE_MASS_G","CUBES"):
            self.assertIn("`"+knob+"`", self.doc)
    def test_grid_value_anchors_in_doc(self):
        self.assertIn("48 points, belt 100/150/200 mm/s x mass 50/200/350/500 g x", self.doc)
        self.assertIn("arrival gap 4.6/7.57/9.0/11.0 s, 12 cubes, 3 colours", self.doc)
        self.assertIn("12/48", self.doc)
    def test_measured_anchors_doc_only(self):
        # Dash gate record, not re-measured here; analytic grid != measured point
        for s in ("MEASURED-VERIFIED 12/12", "cycle 10.36 s/cube", "saturation 0.79%", "13.0 cubes/min claim are withdrawn"):
            self.assertIn(s, self.doc)
        self.assertIn("100 mm/s belt, 50 g,", self.doc); self.assertIn("arrival gap 11.0 s, 12 cubes, 3 colours", self.doc)
if __name__ == "__main__": unittest.main()
