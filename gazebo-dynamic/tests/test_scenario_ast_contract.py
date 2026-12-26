"""Static AST contract: scenario.py constants/REGATE (#487). No exec."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "scenario.py"
CONSTANTS = {
    "BELT_TOP_Z": 0.18, "BOX_Y": -0.165, "BOX_Z": 0.22, "BOX_WALL_H": 0.055,
    "BOX_WALL_T": 0.006, "PLACE_Z": 0.36, "PLACE_Z_MAX": 0.42,
    "MAX_CLAIMED_PER_COLOR": 4, "SPAWN_X0": -0.65, "LEGACY_SPACING_M": 0.46,
    "BELT_DOWNSTREAM_X": 0.55, "LEGACY_BELT_LENGTH_M": 3.6,
    "_RB": 0.07465, "_RP": 0.0347, "_L1": 0.1299, "_L2": 0.3157, "_ZB": 0.62,
    "Q_MIN": -0.35, "Q_MAX": 1.45, "MOVE_S": 3.78, "DWELL_S": 0.50,
    "MEASURED_CYCLE_S": 8.73, "TORQUE_CAP_NM": 1.40, "G": 9.81,
    "PICK_WINDOW_M": 0.35,
}
BANNED = {"eval", "exec", "__import__", "subprocess", "system"}


def assigns(tree):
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
        elif isinstance(target, ast.Tuple):
            for name, val in zip(target.elts, value):
                if isinstance(name, ast.Name):
                    out[name.id] = val
    return out


def check(text):
    errors, tree = [], ast.parse(text)
    got = assigns(tree)
    for name, want in CONSTANTS.items():
        if got.get(name) != want:
            errors.append(f"{name} = {got.get(name)} != {want}")
    if got.get("COLORS") != {"red": (0.85, 0.08, 0.08), "green": (0.08, 0.70, 0.15),
                             "blue": (0.08, 0.25, 0.90), "yellow": (0.95, 0.80, 0.10)}:
        errors.append(f"COLORS {got.get('COLORS')}")
    if got.get("COLOR_ORDER") != ["red", "green", "blue", "yellow"]:
        errors.append("COLOR_ORDER mismatch")
    if got.get("SLOT_XY") != [(-0.018, -0.005), (0.016, 0.012)]:
        errors.append(f"SLOT_XY {got.get('SLOT_XY')}")
    if got.get("REGATE") != {"belt_speed": 0.100, "mass_g": 50,
                             "arrival_gap_s": 11.0, "cubes": 12, "n_colors": 3}:
        errors.append(f"REGATE {got.get('REGATE')}")
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            fn = node.func
            name = fn.id if isinstance(fn, ast.Name) else \
                fn.attr if isinstance(fn, ast.Attribute) else None
            if name in BANNED:
                errors.append(f"banned call {name}")
    return errors


class TestScenarioAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace('"arrival_gap_s": 11.0',
                                                '"arrival_gap_s": 9.0')))
        self.assertTrue(check(self.text.replace("TORQUE_CAP_NM = 1.40",
                                                "TORQUE_CAP_NM = 1.41")))


if __name__ == "__main__":
    unittest.main()
