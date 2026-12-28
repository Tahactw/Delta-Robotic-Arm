"""log_triage.py indent-level widths vs RUNBOOK.md (#3199). Static text only."""
import unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class IndentLevels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lines = SCRIPT.read_text(encoding="utf-8").splitlines()
        cls.widths = Counter(len(x) - len(x.lstrip(" "))
                             for x in lines if x.strip())
        cls.tabs = sum(1 for x in lines if x[:1] == "\t")
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_widths_exact(self):
        self.assertEqual(self.widths, Counter({0: 50, 2: 15, 4: 151, 7: 1, 8: 108, 12: 39, 16: 3, 20: 2, 15: 2, 19: 5, 14: 9, 27: 1, 24: 2, 29: 2}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
        self.assertEqual(self.tabs, 0)
    def test_total(self):
        self.assertEqual(sum(self.widths.values()), 390)
if __name__ == "__main__":
    unittest.main()
