"""Static AST contract: delta_bridge conversions.py (#524). No exec."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "delta_bridge" / "delta_bridge" / "conversions.py"
CONSTANTS = {"JOINT_NAMES": ("motor0", "motor1", "motor2"), "Q_MIN": -0.9,
             "Q_MAX": 1.9, "TORQUE_CAP_NM": 1.40, "MAX_NAME_LEN": 64,
             "BELT_MIN": -1.0, "BELT_MAX": 1.0,
             "BELT_GZ_TOPIC": "/model/conveyor/link/belt/track_cmd_vel"}
FUNCS = ["validate_joint_cmd", "trajectory_point_cmd", "sanitize_label",
         "joint_cmd_vector3d", "clamp_torque", "suction_cmd", "phase_cmd",
         "validate_belt_cmd"]


def check(text):
    errors, tree = [], ast.parse(text)
    imports = []
    for n in tree.body:
        if isinstance(n, ast.Import):
            imports += [a.name for a in n.names]
        elif isinstance(n, ast.ImportFrom):
            imports.append(n.module)
    if imports != ["math"]:
        errors.append(f"imports {imports} != [math] (no rclpy/gz)")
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
    funcs = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
    if funcs != FUNCS:
        errors.append(f"functions {funcs}")
    if text.count("math.isfinite") < 3:
        errors.append("finite guards missing")
    for anchor in ["isinstance(v, bool)", "Q_MIN <= v <= Q_MAX",
                   "BELT_MIN <= v <= BELT_MAX"]:
        if anchor not in text:
            errors.append(f"guard anchor {anchor!r} missing")
    return errors


class TestConversionsAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace('"motor1"', '"motorX"')))
        self.assertTrue(check(self.text.replace("Q_MIN, Q_MAX = -0.9, 1.9",
                                                "Q_MIN, Q_MAX = -0.9, 2.0")))


if __name__ == "__main__":
    unittest.main()
