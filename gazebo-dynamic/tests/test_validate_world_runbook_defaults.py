"""validate_world.py default values vs RUNBOOK.md anchors (#1320).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


class ValidateWorldDefaults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ",
                          RUNBOOK.read_text(encoding="utf-8"))

    def test_defaults_exact(self):
        self.assertIn('nargs="*"', self.script)
        self.assertEqual(self.script.count("default=[]"), 2)
        self.assertIn('action="append"', self.script)
        self.assertIn("Defaults to ../worlds/pickplace.sdf",
                      self.script)
        self.assertIn('action="store_true"', self.script)

    def test_runbook_default_anchors(self):
        self.assertIn("gz sdf -k worlds/pickplace.sdf", self.flat)
        self.assertIn("SEED=7, CUBES=6, BELT=0.10", self.flat)

    def test_strict_defaults_off_divergence(self):
        # Divergence: strict flags default off (store_true); RUNBOOK
        # gz sdf -k failure stops the run unconditionally.
        self.assertIn("Treat warnings as validation failures",
                      self.script)
        self.assertIn("يفشل ويوقف التشغيل", self.flat)


if __name__ == "__main__":
    unittest.main()
