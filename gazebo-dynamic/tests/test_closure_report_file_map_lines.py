"""closure_report.py physical line lengths vs FILE_MAP.md (#3051). Static text only."""
import unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class Lines(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lines = SCRIPT.read_text(encoding="utf-8").splitlines()
        cls.lengths = Counter(len(x) for x in cls.lines)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({22: 3, 64: 1, 0: 32, 71: 5, 62: 1, 65: 1, 70: 1, 68: 3, 28: 4, 11: 3, 53: 4, 54: 1, 69: 7, 6: 1, 47: 4, 61: 4, 49: 2, 59: 4, 3: 1, 34: 3, 15: 2, 10: 3, 14: 2, 9: 3, 21: 2, 57: 2, 18: 3, 52: 1, 25: 3, 45: 2, 26: 8, 19: 4, 33: 3, 12: 3, 42: 2, 38: 3, 27: 1, 66: 1, 5: 2, 43: 3, 60: 1, 39: 2, 72: 4, 29: 3, 13: 3, 41: 3, 63: 1, 17: 3, 36: 1, 32: 3, 78: 1, 81: 1, 24: 1, 56: 4, 35: 1, 40: 4, 16: 4, 67: 2, 31: 1, 23: 2, 48: 1, 37: 1, 8: 1, 20: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(len(self.lines), 187)
if __name__ == "__main__":
    unittest.main()
