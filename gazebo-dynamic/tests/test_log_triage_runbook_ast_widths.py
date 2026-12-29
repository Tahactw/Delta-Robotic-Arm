"""log_triage.py AST col-span widths vs RUNBOOK.md (#3712). Static AST."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.widths, Counter({3: 170, 34: 7, 15: 48, 10: 91, 11: 60, 17: 18, 48: 7, 24: 27, 37: 9, 25: 20, 29: 25, 22: 22, 32: 17, 30: 21, 41: 12, 77: 3, 55: 3, 84: 6, 82: 3, 16: 45, 18: 41, 59: 3, 42: 6, 39: 15, 27: 17, 101: 1, 56: 5, 20: 33, 8: 66, 4: 182, 6: 158, 9: 100, 5: 134, 23: 36, 1: 179, 26: 26, 14: 46, 60: 11, 36: 22, 73: 4, 13: 33, 33: 10, 38: 14, 28: 14, 19: 40, 50: 9, 80: 6, 54: 9, 78: 6, 92: 5, 12: 49, 75: 6, 72: 7, 85: 8, 45: 5, 46: 8, 53: 6, 31: 20, 58: 5, 40: 9, 51: 6, 65: 3, 74: 5, 88: 4, 63: 4, 71: 6, 35: 11, 83: 7, 91: 5, 70: 6, 79: 1, 97: 2, 69: 7, 87: 4, 68: 9, 93: 2, 43: 13, 52: 4, 21: 35, 76: 2, 7: 67, 2: 53, 81: 5, 49: 3, 64: 4, 57: 4, 61: 4, -7: 2, -8: 1, 62: 4, 44: 8, 66: 1, -12: 1, 47: 3, -18: 1, -26: 2, -2: 1, -29: 1, -16: 1, -27: 1, -68: 1, -74: 1, 67: 2, -5: 1, -19: 1, -30: 1, -64: 1, -53: 1, -61: 1, -38: 1, -48: 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.widths.values()), 2283)
        self.assertEqual(max(self.widths), 101)
if __name__ == "__main__":
    unittest.main()
