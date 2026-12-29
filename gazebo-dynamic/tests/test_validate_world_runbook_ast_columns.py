"""validate_world.py AST col_offset distribution vs RUNBOOK.md (#3683). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class AstColumns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.cols = Counter(x.col_offset for x in ast.walk(tree)
                           if hasattr(x, "col_offset"))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_cols_exact(self):
        self.assertEqual(self.cols, Counter({0: 45, 23: 67, 7: 27, 24: 56, 33: 45, 32: 26, 43: 22, 20: 123, 19: 65, 29: 45, 39: 25, 25: 57, 34: 30, 21: 88, 15: 133, 47: 30, 16: 179, 13: 48, 4: 217, 1: 2, 46: 18, 73: 7, 30: 38, 5: 2, 50: 20, 22: 46, 3: 2, 49: 19, 17: 47, 27: 51, 36: 55, 31: 52, 40: 22, 48: 23, 57: 10, 14: 44, 53: 21, 28: 39, 18: 44, 26: 46, 51: 23, 42: 24, 12: 299, 11: 119, 35: 32, 10: 9, 59: 10, 76: 8, 37: 37, 41: 31, 38: 41, 44: 17, 62: 15, 79: 4, 52: 23, 8: 268, 9: 3, 61: 10, 67: 13, 69: 6, 60: 11, 77: 3, 54: 20, 70: 7, 56: 12, 45: 15, 55: 16, 78: 6, 58: 9, 92: 1, 65: 7, 90: 2, 64: 10, 87: 2, 85: 1, 63: 3, 66: 9, 68: 5, 86: 1, 72: 7, 80: 5, 71: 9, 74: 2, 81: 1, 82: 1, 75: 4}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.cols.values()), 3097)
        self.assertEqual(max(self.cols), 92)
if __name__ == "__main__":
    unittest.main()
