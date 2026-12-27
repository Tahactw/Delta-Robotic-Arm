"""hw_interface_check.py limit anchors vs hardware_interface.json (#1089).

Static only: AST/JSON, checker never imported/executed.
"""
import ast
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "hw_interface_check.py"
CONTRACT = GD / "hardware_interface.json"


def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            try:
                consts[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
    return consts


class HwCheckJsonLimitsParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.contract = json.loads(CONTRACT.read_text(encoding="utf-8"))
        cls.limits = cls.contract["limits"]
        cls.script = SCRIPT.read_text(encoding="utf-8")

    def test_torque_and_pid_limits_agree(self):
        self.assertEqual(self.consts["EXPECTED"],
                         {"torque_cap_nm": self.limits["torque_cap_nm"]})
        self.assertEqual(self.limits["torque_cap_nm"], 1.40)
        for key, want in self.consts["PID"].items():
            self.assertEqual(self.limits["pid"][key], want, key)
        self.assertEqual(self.consts["PID"],
                         {"kp": 8.0, "kd": 0.55, "ki": 1.2,
                          "integral_clamp": 0.03})
        freeze = self.limits["pid"]["integral_freeze_condition"]
        self.assertIn("tau != u", freeze)
        self.assertIn("err*u > 0", freeze)

    def test_suction_and_log_column_anchors(self):
        self.assertEqual(self.limits["suction"]["force_cap_n"], 8.0)
        self.assertEqual(self.limits["suction"]["engage_serr_m"],
                         0.028)
        self.assertIn("DEFECT", self.limits["suction"]["law_status"])
        cols = self.contract["log_columns"]
        self.assertEqual(len(cols), 32)
        self.assertEqual(cols[-10:],
                         ["rod_twist_max_deg", "cube_lat_mm", "engaged",
                          "suction_force_n"]
                         + [f"spin{i}" for i in range(6)])
        self.assertIn("len(cols) != 32", self.script)

    def test_placeholder_anchor(self):
        text = json.dumps(self.contract, ensure_ascii=False)
        self.assertGreaterEqual(text.count("[يُستكمل"), 5)
        self.assertIn('text.count("[يُستكمل") < 5', self.script)


if __name__ == "__main__":
    unittest.main()
