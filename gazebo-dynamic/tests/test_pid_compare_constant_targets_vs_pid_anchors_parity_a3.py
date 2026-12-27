"""#1507 pid_compare.py module-level constant targets vs PID.md anchors (static, no import)."""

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

SRC = ROOT / "scripts" / "pid_compare.py"; DOC = ROOT / "PID.md"
class PidCompareConstantTargetsVsPid(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a = assigns(SRC); cls.doc = DOC.read_text()
        cls.flat = [n for names,_,_ in cls.a for n in names]
    def test_exact_module_level_assignment_targets(self):
        self.assertEqual([n for n,_,_ in self.a], [("KP","KD","KI_PID"),("DAMPING","FRICTION"),("Q_START","Q_STEP","T_END","DT"),("INTEGRAL_CLAMP",)])
        self.assertEqual(self.flat, ["KP","KD","KI_PID","DAMPING","FRICTION","Q_START","Q_STEP","T_END","DT","INTEGRAL_CLAMP"])
        self.assertFalse(any(ann for _,_,ann in self.a))
    def test_exact_constant_values(self):
        self.assertEqual([v for _,v,_ in self.a], ["(8.0, 0.55, 1.2)","(0.02, 0.011)","(0.24, 0.2, 3.0, 0.001)","0.03"])
        self.assertAlmostEqual(0.03*1.2, 0.036)  # integral authority anchor
        self.assertAlmostEqual(0.24+0.2, 0.44)    # step target anchor
    def test_constant_names_absent_from_doc_divergence(self):
        for n in self.flat:
            self.assertIsNone(re.search(r"\b"+n+r"\b", self.doc), n)
        # doc uses lowercase gain spellings / env names instead
        for s in ("kp=8, kd=0.55, ki=1.2", "DELTA_KP/DELTA_KD/DELTA_KI", "ki=0"):
            self.assertIn(s, self.doc)
    def test_value_anchors_in_doc(self):
        for s in ("integral clamp ±0.03", "hard cap 1.40 N·m", "damping 0.02", "friction 0.011", "instant step 0.24→0.44 rad, 3 s @ 1 ms", "0.036 N·m"):
            self.assertIn(s, self.doc)
    def test_layers_kept_separate(self):
        self.assertIn("Layer 1 — deterministic step bench", self.doc)  # analytic bench
        self.assertIn("Layer 2 — Gazebo same-scenario seed gates", self.doc)  # measured, Dash gate
        self.assertIn("PD seed 42", self.doc); self.assertIn("not claimed", self.doc)
if __name__ == "__main__": unittest.main()
