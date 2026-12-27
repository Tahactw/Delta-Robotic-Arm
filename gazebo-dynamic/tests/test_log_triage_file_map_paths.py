"""log_triage.py file path names vs FILE_MAP.md log anchors (#1267).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
FILE_MAP = GD / "FILE_MAP.md"


class LogTriageFileMapPaths(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.tokens = set(re.findall(r"`([^`\s]+)`",
                                    FILE_MAP.read_text(encoding="utf-8")))

    def test_seeded_path_templates(self):
        self.assertIn('f"run_result_seed{seed}.json"', self.script)
        self.assertIn('f"control_log_seed{seed}.csv"', self.script)
        self.assertIn('"--seeds", default="7,42"', self.script)

    def test_expanded_paths_in_file_map(self):
        for rel in ("results/run_result_seed7.json",
                    "results/run_result_seed42.json",
                    "results/control_log_seed7.csv",
                    "results/control_log_seed42.csv"):
            self.assertIn(rel, self.tokens)

    def test_unseeded_divergence(self):
        # Divergence: FILE_MAP also anchors unseeded duplicates
        # log_triage never reads (seeded names only).
        self.assertIn("results/control_log.csv", self.tokens)
        self.assertIn("results/run_result.json", self.tokens)
        self.assertNotIn('"control_log.csv"', self.script)


if __name__ == "__main__":
    unittest.main()
