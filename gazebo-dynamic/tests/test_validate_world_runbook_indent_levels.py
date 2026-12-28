"""validate_world.py indent-level widths vs RUNBOOK.md (#3200). Static text only."""
import unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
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
        self.assertEqual(self.widths, Counter({0: 56, 2: 11, 4: 168, 8: 183, 12: 152, 16: 56, 20: 19, 24: 3, 28: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
        self.assertEqual(self.tabs, 0)
    def test_total(self):
        self.assertEqual(sum(self.widths.values()), 649)
if __name__ == "__main__":
    unittest.main()
