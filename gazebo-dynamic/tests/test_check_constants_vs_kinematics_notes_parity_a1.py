"""Cross-file parity pin (#904, Agent 1).

Static only: AST-parse ros2/check_constants.py expected constants and
parse gazebo-dynamic/KINEMATICS_NOTES.md anchors. Never import or
execute target code. Pins current agreement/divergence exactly.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _checker_constants():
    tree = ast.parse((ROOT / "ros2/check_constants.py").read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name):
            try:
                out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
    return out


class CheckConstantsNotesParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.checker = _checker_constants()
        cls.notes = (ROOT / "gazebo-dynamic/KINEMATICS_NOTES.md").read_text(
            encoding="utf-8")
        cls.table = {
            m.group(1): float(m.group(2))
            for m in re.finditer(
                r"^\| `(Rb|Rp|L1|L2|ZB)` \| ([\d.]+) \|", cls.notes, re.M)
        }

    def test_checker_expected_values(self):
        self.assertEqual(self.checker["EXPECTED_MM"],
                         {"Rb": 74.65, "Rp": 34.7, "L1": 129.9, "L2": 315.7})
        self.assertEqual(self.checker["EXPECTED_CAP"], 1.40)
        self.assertEqual(self.checker["JOINTS"], ["motor0", "motor1", "motor2"])
        self.assertEqual(self.checker["TOL"], 1e-9)

    def test_notes_table_agrees_with_checker_mm(self):
        self.assertEqual(self.table, {"Rb": 0.07465, "Rp": 0.0347,
                                      "L1": 0.1299, "L2": 0.3157, "ZB": 0.62})
        for name, mm in self.checker["EXPECTED_MM"].items():
            self.assertEqual(round(self.table[name] * 1000.0, 10), mm, name)
        # ZB is documented in the notes but has no checker expected value.
        self.assertNotIn("ZB", self.checker["EXPECTED_MM"])

    def test_notes_mm_and_older_model_anchors(self):
        self.assertIn("74.65 / 34.7 / 129.9 / 315.7", self.notes)
        # Older scripts/delta_kinematics.py values noted as superseded.
        self.assertIn("316.4", self.notes)
        self.assertIn("34.8", self.notes)
        self.assertIn("PHIS = 90°, 210°, 330°", self.notes)

    def test_torque_cap_only_in_checker(self):
        self.assertEqual(self.checker["EXPECTED_CAP"], 1.40)
        self.assertNotIn("1.40", self.notes)
        self.assertNotIn("torque", self.notes.lower())


if __name__ == "__main__":
    unittest.main()
