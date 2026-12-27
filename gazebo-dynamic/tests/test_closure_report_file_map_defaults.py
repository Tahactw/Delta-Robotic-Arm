"""closure_report.py default values vs FILE_MAP.md anchors (#1321).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


class ClosureFileMapDefaults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_defaults_exact(self):
        self.assertIn('"--warn-mm", type=float, default=1.0',
                      self.script)
        self.assertIn('"--fail-mm", type=float, default=3.0',
                      self.script)
        self.assertIn('add_argument("csv"', self.script)
        self.assertIn('"control_log*.csv"', self.script)

    def test_file_map_anchors(self):
        for rel in ("results/control_log.csv",
                    "results/control_log_seed7.csv",
                    "results/control_log_seed42.csv"):
            self.assertIn(rel, self.file_map)

    def test_defaults_absent_from_file_map(self):
        # Divergence: FILE_MAP anchors paths only, no thresholds.
        self.assertNotIn("--warn-mm", self.file_map)
        self.assertNotIn("--fail-mm", self.file_map)
        self.assertEqual(set(re.findall(r"--[a-z][a-z-]*",
                                        self.file_map)), set())


if __name__ == "__main__":
    unittest.main()
