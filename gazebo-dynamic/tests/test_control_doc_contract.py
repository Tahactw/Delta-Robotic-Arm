"""Static contract: CONTROL.md PID/PD + control-realism defaults (#313).

Stdlib text/AST parsing only; no target code is imported or executed.
"""
import ast
import re
import unittest
from pathlib import Path

GAZEBO = Path(__file__).resolve().parents[1]
DOC = GAZEBO / "CONTROL.md"
SCRIPTS = GAZEBO / "scripts"


def constants(path):
    tree = ast.parse(path.read_text())
    out = {}
    for node in tree.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        target = node.targets[0]
        try:
            value = ast.literal_eval(node.value)
        except (ValueError, SyntaxError):
            continue
        if isinstance(target, ast.Name):
            out[target.id] = value
        elif isinstance(target, ast.Tuple) and isinstance(value, tuple):
            for elt, val in zip(target.elts, value):
                if isinstance(elt, ast.Name):
                    out[elt.id] = val
    return out


def errors(doc, pid, control, main_text):
    errs = []
    expected = {"kp": pid.get("KP"), "kd": pid.get("KD"), "ki": pid.get("KI")}
    if expected != {"kp": 8.0, "kd": 0.55, "ki": 1.2}:
        errs.append(f"pid_pd_metrics gains drifted: {expected}")
    for name, value in expected.items():
        if f"{name}={value}" not in doc:
            errs.append(f"CONTROL.md missing {name}={value}")
    if "PD (ki=0)" not in doc:
        errs.append("PD ki=0 not documented")
    cap = pid.get("TORQUE_CAP_NM")
    if cap != 1.40 or control.get("TORQUE_CAP_NM") != cap:
        errs.append("torque cap mismatch pid_pd_metrics/control.py")
    if f"cap {cap:.2f} N*m" not in doc:
        errs.append("CONTROL.md torque cap value mismatch")
    clamp = pid.get("INTEGRAL_CLAMP")
    if clamp != 0.03 or f"integral clamp +/-{clamp:.2f}" not in doc:
        errs.append("integral clamp mismatch")
    # Analytic step arithmetic, recomputed (not Gazebo-measured).
    if "ANALYTIC single-joint step" not in doc or "not Gazebo-measured" not in doc:
        errs.append("analytic / not Gazebo-measured labelling missing")
    if "0.2 rad step" not in doc or "0.10 N*m" not in doc:
        errs.append("analytic step/disturbance missing")
    pd_err = 0.10 / expected["kp"]
    pid_err = (0.10 - expected["ki"] * clamp) / expected["kp"]
    if f"{pid_err:.3f} rad" not in doc or f"{pd_err:.4f} rad" not in doc:
        errs.append("final-error values do not match recomputed arithmetic")
    for flag in ("--control-realism", "CONTROL_REALISM=1"):
        if flag not in doc:
            errs.append(f"{flag} not documented")
    if "--control-realism" not in main_text or "CONTROL_REALISM" not in main_text:
        errs.append("control-realism flag/env missing in main.py")
    if "Off by default" not in doc:
        errs.append("control-realism off-by-default not documented")
    if "action='store_true'" not in main_text:
        errs.append("control-realism not opt-in in main.py")
    return errs


class ControlDocContract(unittest.TestCase):
    def setUp(self):
        self.doc = DOC.read_text()
        self.pid = constants(SCRIPTS / "pid_pd_metrics.py")
        self.control = constants(SCRIPTS / "control.py")
        self.main = (SCRIPTS / "main.py").read_text()

    def check(self, doc):
        return errors(doc, self.pid, self.control, self.main)

    def test_control_doc_contract(self):
        self.assertEqual(self.check(self.doc), [])

    def test_mutations_fail(self):
        self.assertTrue(self.check(self.doc.replace("ki=1.2", "ki=0")))
        self.assertTrue(self.check(self.doc.replace("cap 1.40 N*m", "cap 1.50 N*m")))
        self.assertTrue(self.check(self.doc.replace("not Gazebo-measured", "measured")))


if __name__ == "__main__":
    unittest.main()
