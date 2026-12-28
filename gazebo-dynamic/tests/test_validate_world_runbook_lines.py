"""validate_world.py physical line lengths vs RUNBOOK.md (#3050). Static text only."""
import unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class Lines(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lines = SCRIPT.read_text(encoding="utf-8").splitlines()
        cls.lengths = Counter(len(x) for x in cls.lines)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({22: 11, 49: 7, 0: 63, 41: 15, 53: 9, 65: 8, 69: 6, 70: 7, 43: 14, 66: 10, 71: 7, 9: 12, 63: 8, 51: 8, 11: 4, 60: 2, 57: 8, 52: 3, 88: 2, 59: 8, 92: 2, 3: 1, 34: 10, 15: 4, 26: 14, 10: 7, 44: 9, 48: 10, 24: 21, 47: 7, 42: 7, 20: 14, 1: 5, 50: 3, 16: 12, 73: 8, 19: 8, 23: 10, 25: 9, 18: 14, 83: 3, 39: 8, 32: 16, 80: 4, 33: 9, 35: 11, 31: 7, 36: 8, 17: 18, 21: 14, 93: 1, 13: 9, 14: 6, 27: 13, 37: 9, 61: 13, 28: 16, 12: 5, 38: 10, 29: 9, 56: 2, 30: 9, 77: 4, 45: 9, 55: 2, 67: 4, 5: 12, 76: 5, 58: 6, 74: 10, 62: 5, 75: 8, 46: 8, 78: 7, 40: 5, 8: 2, 86: 2, 68: 2, 54: 5, 84: 2, 6: 2, 89: 2, 79: 2, 72: 9, 85: 1, 98: 1, 82: 2, 90: 2, 94: 3, 87: 2, 96: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(len(self.lines), 712)
if __name__ == "__main__":
    unittest.main()
