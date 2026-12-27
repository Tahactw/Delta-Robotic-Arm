"""Cross-file parity: pid_pd_metrics.py constants vs pid_pd_response.m (#909).

Static only (AST + text parse); neither target is imported or executed.
Pins current agreement/divergence of the analytic layers, not runtime.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY = ROOT / "gazebo-dynamic" / "scripts" / "pid_pd_metrics.py"
M = ROOT / "octave-pid-a" / "pid_pd_response.m"


def _eval(node):
    return eval(compile(ast.Expression(node), "<const>", "eval"),
                {"__builtins__": {}}, {})


def py_constants():
    tree = ast.parse(PY.read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            tgt = node.targets[0]
            if isinstance(tgt, ast.Tuple):
                for name, val in zip(tgt.elts, node.value.elts):
                    out[name.id] = _eval(val)
            elif isinstance(tgt, ast.Name):
                try:
                    out[tgt.id] = _eval(node.value)
                except Exception:
                    pass
        if isinstance(node, ast.FunctionDef) and node.name == "simulate":
            args = node.args
            for name, default in zip(args.args[-len(args.defaults):],
                                     args.defaults):
                try:
                    out["simulate." + name.arg] = _eval(default)
                except Exception:
                    out["simulate." + name.arg] = ast.unparse(default)
    return out


def octave_assignments():
    text = M.read_text(encoding="utf-8")
    # Only the header assignment block, before the first function.
    head = "\n".join(line for line in
                     text.split("function", 1)[0].splitlines()
                     if not line.lstrip().startswith("%"))
    out = {}
    for name, expr in re.findall(r"(?<![\w.])(\w+)\s*=\s*([^;]+);", head):
        out[name] = eval(expr.replace("^", "**"),
                         {"__builtins__": {}}, {})
    return out


class TestPidPdOctaveParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.py = py_constants()
        cls.m = octave_assignments()

    def test_gains_agree(self):
        self.assertEqual((self.py["KP"], self.py["KD"], self.py["KI"]),
                         (8.0, 0.55, 1.2))
        self.assertEqual((self.m["kp"], self.m["kd"], self.m["ki_pid"]),
                         (self.py["KP"], self.py["KD"], self.py["KI"]))
        # Divergence pin: PD ki is 0 only on the Octave side by name;
        # Python passes literal 0.0 for PD, KI stays the PID value.
        self.assertEqual(self.m["ki_pd"], 0.0)
        self.assertNotEqual(self.m["ki_pd"], self.py["KI"])

    def test_limits_and_plant_agree(self):
        self.assertEqual(self.py["TORQUE_CAP_NM"], 1.40)
        self.assertEqual(self.m["cap"], self.py["TORQUE_CAP_NM"])
        self.assertEqual(self.py["INTEGRAL_CLAMP"], 0.03)
        self.assertEqual(self.m["iclamp"], self.py["INTEGRAL_CLAMP"])
        self.assertEqual(self.py["DAMPING"], 0.02)
        self.assertEqual(self.m["damping"], self.py["DAMPING"])
        self.assertAlmostEqual(self.m["inertia"], self.py["INERTIA"],
                               delta=1e-15)

    def test_scenario_defaults_agree(self):
        expected = {"step": 0.2, "disturbance": 0.10,
                    "duration": 3.0, "dt": 0.001}
        for key, value in expected.items():
            self.assertEqual(self.py["simulate." + key], value, key)
            self.assertEqual(self.m[key], value, key)

    def test_simulate_defaults_reference_constants(self):
        # kp/kd/cap defaults are the module constants, not literals,
        # so the Octave literals above are the only numeric copies.
        self.assertEqual(self.py["simulate.kp"], "KP")
        self.assertEqual(self.py["simulate.kd"], "KD")
        self.assertEqual(self.py["simulate.cap"], "TORQUE_CAP_NM")


if __name__ == "__main__":
    unittest.main()
