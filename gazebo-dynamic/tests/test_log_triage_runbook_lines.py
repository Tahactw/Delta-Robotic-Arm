"""log_triage.py physical line lengths vs RUNBOOK.md (#3049). Static text only."""
import unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class Lines(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lines = SCRIPT.read_text(encoding="utf-8").splitlines()
        cls.lengths = Counter(len(x) for x in cls.lines)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({22: 7, 65: 3, 0: 52, 56: 5, 75: 5, 71: 10, 42: 6, 70: 6, 69: 3, 66: 3, 37: 4, 62: 6, 50: 4, 67: 3, 68: 5, 64: 6, 21: 5, 55: 6, 43: 7, 63: 5, 9: 6, 48: 7, 60: 1, 3: 1, 34: 6, 15: 4, 10: 6, 11: 2, 17: 9, 24: 3, 29: 10, 32: 7, 30: 5, 41: 3, 77: 5, 27: 6, 13: 4, 40: 4, 20: 3, 36: 3, 31: 8, 16: 7, 23: 5, 54: 5, 84: 7, 52: 6, 58: 4, 28: 5, 46: 4, 90: 3, 82: 6, 8: 5, 39: 5, 35: 7, 96: 3, 18: 1, 79: 4, 25: 5, 14: 2, 61: 3, 76: 5, 47: 5, 89: 6, 49: 2, 33: 3, 59: 5, 87: 3, 57: 2, 74: 3, 19: 1, 38: 3, 72: 5, 92: 3, 95: 5, 78: 7, 88: 4, 44: 8, 26: 4, 98: 1, 5: 4, 86: 2, 80: 4, 51: 2, 83: 1, 101: 1, 73: 4, 93: 1, 45: 3, 91: 3, 97: 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(len(self.lines), 442)
if __name__ == "__main__":
    unittest.main()
