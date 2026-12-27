"""Static parity: pid_pd_metrics.py constants vs PID.md anchors (#1204).

AST/text only; the script is not imported or executed, Octave not run.
Analytic script layer vs bench/measured PID.md layers stay separate.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S = ROOT / "scripts" / "pid_pd_metrics.py"
D = ROOT / "PID.md"


def assigns():
    out = {}
    for n in ast.parse(S.read_text()).body:
        if isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name):
                    out[t.id] = n.value
    return out


class PidPdMetricsPidAnchorParityA3(unittest.TestCase):
    def test_gain_constants_exact_vs_doc(self):
        a = assigns()
        self.assertEqual(ast.literal_eval(a["KP"]), 8.0) if "KP" in a else None
        text = S.read_text()
        self.assertIn("KP, KD, KI = 8.0, 0.55, 1.2", text)
        doc = D.read_text()
        self.assertIn("kp=8, kd=0.55, ki=1.2", doc)
        self.assertIn("PD = same everything, `ki=0`", doc)

    def test_cap_and_clamp_constants_vs_doc(self):
        a = assigns()
        self.assertEqual(ast.literal_eval(a["TORQUE_CAP_NM"]), 1.40)
        self.assertEqual(ast.literal_eval(a["INTEGRAL_CLAMP"]), 0.03)
        doc = D.read_text()
        self.assertIn("hard cap 1.40 N·m", doc)
        self.assertIn("integral clamp ±0.03", doc)
        # Authority anchor: 0.03 clamp x ki 1.2 = 0.036 N·m in doc prose.
        self.assertIn("caps its authority\nat 0.036 N·m", doc)
        self.assertAlmostEqual(0.03 * 1.2, 0.036)

    def test_plant_constants_and_doc_divergence(self):
        a = assigns()
        self.assertEqual(ast.literal_eval(a["DAMPING"]), 0.02)
        inertia = ast.unparse(a["INERTIA"])
        self.assertEqual(
            inertia,
            "0.0008 + 0.112 * 0.06495 ** 2 + "
            "(2 * 0.019 + 0.055 / 3.0) * 0.1299 ** 2",
        )
        doc = D.read_text()
        self.assertIn("damping 0.02", doc)
        # Doc bench adds friction 0.011; script plant has no friction term.
        self.assertIn("friction 0.011", doc)
        self.assertNotIn("0.011", S.read_text())

    def test_simulate_defaults_vs_bench_anchors(self):
        for n in ast.parse(S.read_text()).body:
            if isinstance(n, ast.FunctionDef) and n.name == "simulate":
                defaults = {
                    arg.arg: ast.literal_eval(d)
                    for arg, d in zip(
                        n.args.args[-len(n.args.defaults):], n.args.defaults
                    )
                    if isinstance(d, ast.Constant)
                }
                break
        self.assertEqual(defaults["step"], 0.2)
        self.assertEqual(defaults["disturbance"], 0.10)
        self.assertEqual(defaults["duration"], 3.0)
        self.assertEqual(defaults["dt"], 0.001)
        doc = D.read_text()
        # Bench step differs: 0.24->0.44 rad, 3 s @ 1 ms. Pin divergence.
        self.assertIn("instant step 0.24→0.44 rad, 3 s @ 1 ms", doc)

    def test_constant_names_not_in_doc_and_layers(self):
        doc = D.read_text()
        for name in ("TORQUE_CAP_NM", "INTEGRAL_CLAMP", "INERTIA", "DAMPING"):
            self.assertIsNone(re.search(rf"\b{name}\b", doc), name)
        text = S.read_text()
        self.assertIn("ANALYTIC, not Gazebo-measured", text)
        self.assertIn("PD seed 42", doc)
        self.assertIn("interrupted by VM restart, not claimed", doc)
        self.assertIn("6/6", doc)


if __name__ == "__main__":
    unittest.main()
