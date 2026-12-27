"""smoothness_report.py columns vs control_log_seed7.csv header (#1059).

Static only: AST/CSV-header, target never imported/executed.
"""
import ast
import csv
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "smoothness_report.py"
LOG = GD / "results" / "control_log_seed7.csv"
EXPECTED_HEADER = ["t", "q0", "q1", "q2", "tau0", "tau1", "tau2",
                   "px", "py", "pz", "suction", "serr", "closure_mm"]


def patterns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    pats, consts = {}, {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            name = n.targets[0].id
            if isinstance(n.value, ast.Call) and n.value.args \
                    and isinstance(n.value.args[0], ast.Constant):
                pats[name] = n.value.args[0].value
            try:
                consts[name] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
    return pats, consts


class SmoothnessSeed7Parity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pats, cls.consts = patterns()
        with open(LOG, newline="", encoding="utf-8") as fh:
            cls.header = next(csv.reader(fh))

    def test_header_exact_and_time_column(self):
        self.assertEqual(self.header, EXPECTED_HEADER)
        self.assertEqual(self.consts["TIME_COLUMNS"],
                         ("t", "time", "timestamp"))
        self.assertIn("t", self.header)
        self.assertEqual(self.consts["DEFAULT_CAP"], 1.40)

    def test_joint_and_torque_columns_match_patterns(self):
        joints = [c for c in self.header
                  if re.match(self.pats["JOINT_RE"], c, re.IGNORECASE)]
        torques = [c for c in self.header
                   if re.match(self.pats["TORQUE_RE"], c, re.IGNORECASE)]
        self.assertEqual(joints, ["q0", "q1", "q2"])
        self.assertEqual(torques, ["tau0", "tau1", "tau2"])

    def test_seed_pattern_matches_filename(self):
        m = re.search(self.pats["SEED_RE"], LOG.name, re.IGNORECASE)
        self.assertIsNotNone(m)
        self.assertEqual(m.group(1), "7")


if __name__ == "__main__":
    unittest.main()
