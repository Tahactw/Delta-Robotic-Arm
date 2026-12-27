"""#1506 seed_gate.py module-level constant targets vs RUNBOOK.md anchors (static, no import)."""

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

SRC = ROOT / "scripts" / "seed_gate.py"; DOC = ROOT / "RUNBOOK.md"
class SeedGateConstantTargetsVsRunbook(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a = assigns(SRC); cls.doc = DOC.read_text()
        cls.flat = [n for names,_,_ in cls.a for n in names]
    def test_exact_module_level_assignment_targets(self):
        self.assertEqual(self.flat, ["DEFAULT_SEEDS","DEFAULT_CAP","DEFAULT_MIN_PICK_SUCCESS_PCT","DEFAULT_MAX_CLOSURE_MEAN_MM","DEFAULT_MAX_CLOSURE_MAX_MM","DEFAULT_MAX_SATURATION_PCT","TORQUE_RE"])
        self.assertTrue(all(len(n)==1 for n,_,_ in self.a))
        self.assertFalse(any(ann for _,_,ann in self.a))
    def test_exact_constant_values(self):
        vals = {n[0]: v for n,v,_ in self.a}
        self.assertEqual(vals["DEFAULT_SEEDS"], "(7, 42)")
        self.assertEqual(vals["DEFAULT_CAP"], "1.4")
        self.assertEqual(vals["DEFAULT_MIN_PICK_SUCCESS_PCT"], "100.0")
        self.assertEqual(vals["DEFAULT_MAX_CLOSURE_MEAN_MM"], "0.5")
        self.assertEqual(vals["DEFAULT_MAX_CLOSURE_MAX_MM"], "5.0")
        self.assertEqual(vals["DEFAULT_MAX_SATURATION_PCT"], "5.0")
        self.assertIn("re.compile", vals["TORQUE_RE"]); self.assertIn("tau|torque", vals["TORQUE_RE"])
    def test_constant_names_absent_from_doc_divergence(self):
        for n in self.flat:
            self.assertIsNone(re.search(r"\b"+n+r"\b", self.doc), n)
        self.assertNotIn("seed_gate", self.doc)  # script unnamed in RUNBOOK
    def test_value_anchors_in_doc(self):
        self.assertIn("1.40 N·m", self.doc)  # DEFAULT_CAP value anchored, name is not
        self.assertIn("SEED=42", self.doc)
        self.assertIn("run_result_seed7.json", self.doc); self.assertIn("run_result_seed42.json", self.doc)
        self.assertIn("6/6", self.doc)
    def test_threshold_values_have_no_doc_anchor(self):
        # 100.0 / 0.5 / 5.0 thresholds are code-only; doc reports observed closure/saturation instead
        self.assertIn("closure_mm", self.doc)
        self.assertNotIn("100.0", self.doc); self.assertNotIn("DEFAULT_", self.doc)
        self.assertIn("≈1%", self.doc)  # observed saturation, under the 5.0 code threshold
if __name__ == "__main__": unittest.main()
