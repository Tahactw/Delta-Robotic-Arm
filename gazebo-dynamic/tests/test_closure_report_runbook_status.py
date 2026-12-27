"""closure_report.py status strings vs RUNBOOK.md closure anchors (#1266).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
RUNBOOK = GD / "RUNBOOK.md"


class ClosureRunbookStatus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ",
                          RUNBOOK.read_text(encoding="utf-8"))

    def test_status_strings_exact(self):
        self.assertIn('print(f"RESULT: FAIL max closure', self.script)
        self.assertIn('print(f"RESULT: PASS max closure', self.script)
        self.assertIn('print("self-test: PASS")', self.script)
        self.assertIn('"--warn-mm", type=float, default=1.0',
                      self.script)
        self.assertIn('"--fail-mm", type=float, default=3.0',
                      self.script)

    def test_runbook_closure_anchors(self):
        self.assertIn("closure_mm", self.flat)
        self.assertIn("متوسط خطأ إغلاق", self.flat)
        self.assertIn("معايير النجاح: 6/6 verified", self.flat)

    def test_result_strings_absent_from_runbook(self):
        # Divergence: RUNBOOK never names closure_report RESULT lines.
        self.assertNotIn("RESULT: PASS", self.flat)
        self.assertNotIn("closure_report", self.flat)


if __name__ == "__main__":
    unittest.main()
