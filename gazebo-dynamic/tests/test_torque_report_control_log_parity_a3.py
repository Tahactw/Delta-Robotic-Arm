"""Static parity: torque_report.py field names vs control_log.csv header (#984).

Stdlib only; parses torque_report.py as AST/text and reads only the CSV
header line. Target code is never imported or executed.
"""
import ast
import csv
import os
import pathlib
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "torque_report.py")
LOG = os.path.join(ROOT, "results", "control_log.csv")

EXPECTED_HEADER = ["t", "q0", "q1", "q2", "tau0", "tau1", "tau2",
                   "px", "py", "pz", "suction", "serr", "closure_mm"]


def module_constants(path):
    tree = ast.parse(pathlib.Path(path).read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name):
                try:
                    out[target.id] = ast.literal_eval(node.value)
                except (ValueError, SyntaxError):
                    pass
    return out


class TestTorqueReportControlLogParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = module_constants(SCRIPT)
        cls.text = pathlib.Path(SCRIPT).read_text(encoding="utf-8")
        with open(LOG, newline="", encoding="utf-8") as fh:
            cls.header = next(csv.reader(fh))
        match = re.search(r'TORQUE_RE = re\.compile\(r"([^"]+)"', cls.text)
        assert match, "TORQUE_RE pattern not found"
        cls.torque_re = re.compile(match.group(1), re.IGNORECASE)

    def test_header_exact(self):
        self.assertEqual(self.header, EXPECTED_HEADER)
        self.assertEqual(len(self.header), 13)

    def test_time_column_parity(self):
        self.assertEqual(self.consts["TIME_COLUMNS"],
                         ("t", "time", "timestamp"))
        present = [c for c in self.consts["TIME_COLUMNS"] if c in self.header]
        # Only the first candidate exists in the committed log.
        self.assertEqual(present, ["t"])
        self.assertEqual(self.header[0], "t")

    def test_torque_columns_matched_exactly(self):
        matched = [c for c in self.header if self.torque_re.match(c)]
        self.assertEqual(matched, ["tau0", "tau1", "tau2"])
        unmatched = [c for c in self.header if not self.torque_re.match(c)]
        self.assertEqual(unmatched,
                         ["t", "q0", "q1", "q2", "px", "py", "pz",
                          "suction", "serr", "closure_mm"])

    def test_torque_pattern_alternatives_absent(self):
        # Pattern also accepts torque<N> / tau_<N>; neither form is in the log.
        self.assertTrue(self.torque_re.match("torque0"))
        self.assertTrue(self.torque_re.match("tau_0"))
        self.assertFalse(any(c.startswith("torque") or c.startswith("tau_")
                             for c in self.header))

    def test_cap_constants(self):
        self.assertEqual(self.consts["DEFAULT_CAP"], 1.4)
        self.assertEqual(self.consts["NEAR_CAP_FRACTION"], 0.9)
        self.assertIn("--cap 1.40", self.text)


if __name__ == "__main__":
    unittest.main()
