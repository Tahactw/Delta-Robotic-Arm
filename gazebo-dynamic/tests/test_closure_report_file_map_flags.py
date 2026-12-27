"""closure_report.py argparse flags vs FILE_MAP.md anchors (#1294).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"
FLAGS = {"--warn-mm", "--fail-mm", "--self-test"}


class ClosureFileMapFlags(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_flag_set_exact(self):
        found = set(re.findall(r'add_argument\("(--[a-z][a-z-]*)"',
                               self.script))
        self.assertEqual(found, FLAGS)
        self.assertIn('add_argument("csv"', self.script)
        self.assertIn('"--warn-mm", type=float, default=1.0',
                      self.script)
        self.assertIn('"--fail-mm", type=float, default=3.0',
                      self.script)

    def test_file_map_has_no_flags(self):
        # Divergence pinned: FILE_MAP anchors paths, no CLI flags.
        self.assertEqual(set(re.findall(r"--[a-z][a-z-]*", self.file_map)),
                         set())
        for flag in FLAGS:
            self.assertNotIn(flag, self.file_map)

    def test_file_map_result_anchors(self):
        for rel in ("results/control_log_seed7.csv",
                    "results/control_log_seed42.csv"):
            self.assertIn(rel, self.file_map)


if __name__ == "__main__":
    unittest.main()
