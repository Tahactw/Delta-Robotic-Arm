"""log_triage.py columns vs control_log.csv header parity (#1058).

Static only: AST/CSV-header, target never imported/executed.
Divergence pinned: committed log is the 13-column header, without
the later phase/spin/engaged columns.
"""
import ast
import csv
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
LOG = GD / "results" / "control_log.csv"
EXPECTED_HEADER = ["t", "q0", "q1", "q2", "tau0", "tau1", "tau2",
                   "px", "py", "pz", "suction", "serr", "closure_mm"]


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


class LogTriageHeaderParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        with open(LOG, newline="", encoding="utf-8") as fh:
            cls.header = next(csv.reader(fh))

    def test_header_exact_13_columns(self):
        self.assertEqual(self.header, EXPECTED_HEADER)

    def test_required_and_frozen_columns_present(self):
        self.assertEqual(self.consts["TORQUE_COLUMNS"],
                         ("tau0", "tau1", "tau2"))
        self.assertEqual(self.consts["FROZEN_COLUMNS"],
                         ("q0", "q1", "q2", "tau0", "tau1", "tau2",
                          "px", "py", "pz"))
        # REQUIRED_COLUMNS = ("t", "closure_mm") + TORQUE_COLUMNS
        required = ("t", "closure_mm") + self.consts["TORQUE_COLUMNS"]
        for col in required + self.consts["FROZEN_COLUMNS"]:
            self.assertIn(col, self.header)

    def test_later_columns_absent_divergence(self):
        for col in ("phase", "qdes0", "saturated", "ff0",
                    "rod_twist_max_deg", "cube_lat_mm", "engaged",
                    "suction_force_n", "spin0"):
            self.assertNotIn(col, self.header)


if __name__ == "__main__":
    unittest.main()
