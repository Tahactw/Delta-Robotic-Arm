"""closure_report.py indent-level widths vs FILE_MAP.md (#3201). Static text only."""
import unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class IndentLevels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lines = SCRIPT.read_text(encoding="utf-8").splitlines()
        cls.widths = Counter(len(x) - len(x.lstrip(" "))
                             for x in lines if x.strip())
        cls.tabs = sum(1 for x in lines if x[:1] == "\t")
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_widths_exact(self):
        self.assertEqual(self.widths, Counter({0: 33, 4: 66, 8: 36, 12: 14, 16: 6}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
        self.assertEqual(self.tabs, 0)
    def test_total(self):
        self.assertEqual(sum(self.widths.values()), 155)
if __name__ == "__main__":
    unittest.main()
