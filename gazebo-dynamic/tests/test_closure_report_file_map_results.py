"""closure_report.py result filenames vs FILE_MAP.md anchors (#1205).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"
RESULT_PATHS = {"results/control_log.csv",
                "results/control_log_seed7.csv",
                "results/control_log_seed42.csv"}


class ClosureFileMapParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.tokens = set(re.findall(r"`([^`\s]+)`",
                                    FILE_MAP.read_text(encoding="utf-8")))

    def test_glob_expansion_in_file_map(self):
        self.assertIn('"control_log*.csv"', self.script)
        self.assertIn('"..", "results"', self.script)
        for rel in RESULT_PATHS:
            self.assertIn(rel, self.tokens)

    def test_seed_label_anchors(self):
        self.assertIn('seed_label("results/control_log_seed42.csv")'
                      ' == "seed42"', self.script)
        self.assertIn('seed_label("results/control_log.csv")'
                      ' == "control_log.csv"', self.script)

    def test_file_map_extra_results_divergence(self):
        # Divergence: FILE_MAP also anchors run_result/video paths
        # closure_report never reads.
        for rel in ("results/run_result_seed7.json",
                    "results/run_result_seed42.json",
                    "results/delta_gazebo.mp4"):
            self.assertIn(rel, self.tokens)
            self.assertNotIn(rel, self.script)


if __name__ == "__main__":
    unittest.main()
