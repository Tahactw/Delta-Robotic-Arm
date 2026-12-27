"""config_check.py referenced paths vs FILE_MAP.md paths parity (#1088).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "config_check.py"
FILE_MAP = GD / "FILE_MAP.md"
CONFIG_PATHS = {"run.sh", "README.md", "RUNBOOK.md",
                "worlds/pickplace.sdf"}


class ConfigCheckFileMapParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")
        cls.map_tokens = set(re.findall(r"`([^`\s]+)`", cls.file_map))

    def test_config_check_default_paths(self):
        self.assertIn('root / "run.sh"', self.script)
        self.assertIn('root / "README.md"', self.script)
        self.assertIn('root / "RUNBOOK.md"', self.script)
        self.assertIn('root / "worlds" / "pickplace.sdf"', self.script)

    def test_all_config_paths_in_file_map(self):
        for rel in CONFIG_PATHS:
            self.assertIn(rel, self.map_tokens)
            self.assertTrue((GD / rel).exists(), rel)

    def test_file_map_superset_divergence(self):
        # Divergence pinned: FILE_MAP also references results and
        # plugin paths config_check never reads.
        for rel in ("results/control_log_seed7.csv",
                    "results/run_result_seed42.json",
                    "plugin/DeltaControl.cc", "DOCS_AUDIT.md"):
            self.assertIn(rel, self.map_tokens)
            self.assertNotIn(rel, self.script)


if __name__ == "__main__":
    unittest.main()
