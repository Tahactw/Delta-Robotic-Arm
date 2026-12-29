"""validate_world.py AST col-span widths vs RUNBOOK.md (#3713). Static AST."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class AstWidths(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.widths = Counter(
            x.end_col_offset - x.col_offset for x in ast.walk(tree)
            if getattr(x, "end_col_offset", None) is not None)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_widths_exact(self):
        self.assertEqual(self.widths, Counter({3: 179, 34: 13, 15: 55, 26: 31, 11: 86, 9: 101, 10: 161, 44: 12, 48: 6, 24: 38, 47: 14, 42: 13, 1: 201, 66: 7, 73: 2, 93: 1, 21: 36, 49: 8, 16: 76, 36: 10, 17: 61, 27: 23, 32: 11, 28: 21, 8: 141, 19: 34, 4: 301, 2: 64, 7: 201, 6: 157, 5: 231, -18: 3, 18: 54, 45: 16, 12: 92, -14: 2, 13: 66, 29: 21, -46: 1, -15: 3, -19: 4, 60: 11, 78: 8, 35: 14, 23: 38, 33: 12, 14: 69, 31: 23, 57: 9, 22: 30, 30: 19, 39: 10, 38: 13, 43: 5, 58: 9, 41: 16, 72: 2, 62: 11, 80: 3, 71: 10, 86: 1, 82: 5, 61: 5, 59: 5, 20: 49, 85: 2, 74: 8, 55: 8, 37: 14, 25: 17, 51: 5, -12: 3, 53: 9, 67: 9, 40: 11, 54: 8, -16: 2, 70: 6, -37: 1, 50: 7, 77: 1, 90: 1, 63: 10, 65: 3, 64: 4, -8: 1, -9: 2, 46: 5, -11: 1, -17: 3, 56: 7, -2: 1, 69: 2, -10: 2, -6: 1, 52: 1, -65: 1, -62: 1, 76: 2, -28: 1, -32: 1, -34: 1, -36: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.widths.values()), 3097)
        self.assertEqual(max(self.widths), 93)
if __name__ == "__main__":
    unittest.main()
