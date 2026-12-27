"""validate_world.py check names vs RUNBOOK.md validation anchors (#1237).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


class ValidateWorldRunbookParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ",
                          RUNBOOK.read_text(encoding="utf-8"))

    def test_check_names_in_script(self):
        for name in ("validate_file", "resolve_model_uri",
                     "resolve_plugin", "REQUIRED_NAME_TAGS",
                     "COLOR_TAGS", "render_text"):
            self.assertIn(name, self.script)
        self.assertIn('{"world", "model", "link", "joint", "sensor"}',
                      self.script)

    def test_runbook_validation_anchors(self):
        self.assertIn("gz sdf -k worlds/pickplace.sdf", self.flat)
        self.assertIn("تحقق من سلامة ملف العالم", self.flat)
        self.assertIn("gz sdf -k` يفشل ويوقف التشغيل", self.flat)

    def test_validator_absent_from_runbook_divergence(self):
        # Divergence pinned: RUNBOOK validates via gz sdf -k,
        # never naming validate_world.py.
        self.assertNotIn("validate_world", self.flat)


if __name__ == "__main__":
    unittest.main()
