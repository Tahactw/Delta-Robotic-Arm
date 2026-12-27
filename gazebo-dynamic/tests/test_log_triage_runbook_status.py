"""log_triage.py severity/status strings vs RUNBOOK.md anchors (#1206).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"
CLASSES = ("missed_pick", "closure_breach", "saturation_burst",
           "stale_rows")


class LogTriageRunbookParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ",
                          RUNBOOK.read_text(encoding="utf-8"))

    def test_anomaly_class_strings_exact(self):
        for cls_name in CLASSES:
            self.assertIn(f'anomalies.append("{cls_name}")',
                          self.script)

    def test_runbook_triage_anchors(self):
        self.assertIn("معايير النجاح: 6/6 verified", self.flat)
        self.assertIn("closure_mm", self.flat)
        self.assertIn("تشبّع عزم ≈1% من العينات", self.flat)
        self.assertIn("verified == 6", self.flat)

    def test_class_names_absent_from_runbook_divergence(self):
        # Divergence pinned: RUNBOOK describes symptoms in Arabic,
        # never the machine class strings.
        for cls_name in CLASSES:
            self.assertNotIn(cls_name, self.flat)


if __name__ == "__main__":
    unittest.main()
