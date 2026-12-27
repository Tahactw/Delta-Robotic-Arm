"""Static parity: pid_compare.py return annotations vs PID.md (#1447).
AST/text only; target code is never imported or executed. Bench is
analytic; PD seed 42 is not claimed.
"""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts/pid_compare.py").read_text()
DOC = (ROOT / "PID.md").read_text()
FUNCS = {n.name: n for n in ast.parse(SRC).body if isinstance(n, ast.FunctionDef)}
def ann(n): return ast.unparse(n.returns) if n.returns else None
def rets(n): return [x.value for x in ast.walk(n) if isinstance(x, ast.Return)]

class TestPidCompareReturnAnnotations(unittest.TestCase):
    def test_exact_functions_all_unannotated(self):
        self.assertEqual(list(FUNCS), ["plant_coeffs","run_step","parse_gazebo_log","main"])
        self.assertEqual({k: ann(v) for k, v in FUNCS.items()}, {k: None for k in FUNCS})
    def test_return_shapes_exact(self):
        self.assertEqual(ast.unparse(rets(FUNCS["plant_coeffs"])[0]), "(inertia, grav)")
        step = rets(FUNCS["run_step"])[0]
        self.assertIsInstance(step, ast.Tuple); self.assertEqual(len(step.elts), 2)
        self.assertEqual([k.value for k in step.elts[0].keys],
            ["ki","payload_kg","overshoot_pct","settling_s","ss_error_mrad",
             "rms_error_mrad","peak_torque_nm","rms_torque_nm","saturation_pct"])
        self.assertEqual(ast.unparse(step.elts[1]), "rows")
        self.assertEqual(rets(FUNCS["main"]), [])
    def test_parse_gazebo_log_return_keys(self):
        dicts = [r for r in rets(FUNCS["parse_gazebo_log"]) if isinstance(r, ast.Dict)]
        keysets = [[k.value for k in d.keys] for d in dicts]
        self.assertIn(["all","no_payload","payload"], keysets)
        self.assertIn(["samples"], keysets)
        self.assertTrue(any("saturation_pct" in ks and "closure_max_mm" in ks for ks in keysets))
    def test_pid_doc_has_no_return_anchors(self):
        self.assertNotIn("->", DOC)
        self.assertIsNone(re.search(r"\breturn\b", DOC, re.I))
        for token in ["plant_coeffs", "run_step", "parse_gazebo_log"]:
            self.assertNotIn(token, DOC)
    def test_value_anchors_and_unclaimed_seed(self):
        for a in ["kp=8, kd=0.55, ki=1.2", "hard cap 1.40 N·m", "integral clamp ±0.03",
                  "0.036 N·m", "PD seed 42", "not claimed"]:
            self.assertIn(a, DOC)
if __name__ == "__main__": unittest.main()
