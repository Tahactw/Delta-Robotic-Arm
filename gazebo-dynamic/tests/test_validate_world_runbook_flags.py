"""validate_world.py argparse flags vs RUNBOOK.md anchors (#1293).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"
FLAGS = {"--model-path", "--plugin-path", "--strict-references",
         "--strict-warnings", "--json"}


class ValidateWorldFlags(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_flag_set_exact(self):
        found = set(re.findall(r'add_argument\(\s*"(--[a-z-]+)"',
                               self.script))
        self.assertEqual(found, FLAGS)
        self.assertIn('"inputs",', self.script)
        self.assertIn('action="append"', self.script)

    def test_runbook_validation_anchor(self):
        self.assertIn("gz sdf -k worlds/pickplace.sdf", self.runbook)

    def test_no_overlap_divergence(self):
        for flag in FLAGS:
            self.assertNotIn(flag, self.runbook)
        self.assertNotIn("validate_world", self.runbook)


if __name__ == "__main__":
    unittest.main()
