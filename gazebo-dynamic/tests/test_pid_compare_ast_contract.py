"""Static AST contract: pid_compare.py gains/layers (#523). No exec."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "pid_compare.py"
CONSTANTS = {"KP": 8.0, "KD": 0.55, "KI_PID": 1.2, "DAMPING": 0.02,
             "FRICTION": 0.011, "Q_START": 0.24, "Q_STEP": 0.20,
             "T_END": 3.0, "DT": 0.001, "INTEGRAL_CLAMP": 0.03}


def check(text):
    errors, tree = [], ast.parse(text)
    got = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            try:
                value = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                continue
            target = node.targets[0]
            if isinstance(target, ast.Name):
                got[target.id] = value
            elif isinstance(target, ast.Tuple):
                for name, val in zip(target.elts, value):
                    if isinstance(name, ast.Name):
                        got[name.id] = val
    for name, want in CONSTANTS.items():
        if got.get(name) != want:
            errors.append(f"{name} = {got.get(name)} != {want}")
    doc = ast.get_docstring(tree) or ""
    for anchor in ["kp=8, kd=0.55", "PID ki=1.2, PD ki=0", "cap 1.40",
                   "Step 0.24 -> 0.44 rad, 3 s, dt=1 ms", "Two layers",
                   "no Gazebo", "never invented"]:
        if anchor not in doc:
            errors.append(f"docstring anchor {anchor!r} missing")
    if "TORQUE_CAP_NM" not in text:
        errors.append("cap imported from control missing")
    return errors


class TestPidCompareAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("KI_PID = 8.0, 0.55, 1.2",
                                                "KI_PID = 8.0, 0.55, 1.3")
                              if "KI_PID = 8.0" in self.text
                              else self.text.replace(", 1.2\n", ", 1.3\n", 1)))
        self.assertTrue(check(self.text.replace("cap 1.40", "cap 1.41")))


if __name__ == "__main__":
    unittest.main()
