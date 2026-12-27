"""closure_report.py referenced result files existence parity (#1057).

Static only: AST/text/CSV-header, target never imported/executed.
"""
import ast
import csv
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
RESULTS = GD / "results"
EXPECTED_FILES = {"control_log.csv", "control_log_seed7.csv",
                  "control_log_seed42.csv"}


class ClosureReportFiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.script)

    def test_referenced_glob_and_column(self):
        self.assertIn('"control_log*.csv"', self.script)
        self.assertIn('COLUMN = "closure_mm"', self.script)
        self.assertIn('"--warn-mm", type=float, default=1.0',
                      self.script)
        self.assertIn('"--fail-mm", type=float, default=3.0',
                      self.script)

    def test_glob_matches_exactly_committed_files(self):
        matched = {p.name for p in RESULTS.glob("control_log*.csv")}
        self.assertEqual(matched, EXPECTED_FILES)

    def test_each_matched_file_has_closure_column(self):
        for name in EXPECTED_FILES:
            with open(RESULTS / name, newline="",
                      encoding="utf-8") as fh:
                header = next(csv.reader(fh))
            self.assertIn("closure_mm", header, name)
            self.assertEqual(header[-1], "closure_mm", name)


if __name__ == "__main__":
    unittest.main()
