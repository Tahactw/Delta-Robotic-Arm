"""log_triage.py AST col_offset distribution vs RUNBOOK.md (#3682). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class AstColumns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.cols = Counter(x.col_offset for x in ast.walk(tree)
                           if hasattr(x, "col_offset"))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_cols_exact(self):
        self.assertEqual(self.cols, Counter({0: 46, 23: 37, 7: 34, 24: 52, 32: 36, 43: 30, 20: 28, 19: 33, 29: 38, 21: 28, 26: 35, 27: 40, 17: 36, 16: 31, 4: 265, 1: 3, 76: 6, 36: 30, 58: 13, 82: 5, 60: 20, 73: 7, 74: 9, 44: 24, 50: 26, 3: 2, 18: 55, 34: 39, 30: 19, 52: 20, 66: 9, 72: 7, 41: 31, 10: 8, 33: 22, 14: 61, 39: 27, 38: 26, 25: 43, 31: 26, 35: 39, 28: 34, 22: 38, 15: 44, 8: 213, 5: 5, 11: 56, 56: 15, 13: 31, 12: 72, 55: 12, 37: 23, 46: 26, 47: 19, 54: 18, 70: 9, 53: 18, 48: 15, 42: 20, 9: 4, 51: 17, 68: 12, 71: 7, 67: 13, 77: 4, 45: 28, 59: 19, 64: 17, 79: 4, 84: 1, 49: 23, 40: 18, 57: 15, 62: 11, 92: 1, 78: 5, 63: 12, 93: 2, 65: 11, 88: 4, 87: 1, 61: 12, 80: 4, 90: 1, 69: 6, 81: 3, 86: 2, 89: 1, 94: 1, 91: 2, 75: 6, 85: 2}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.cols.values()), 2283)
        self.assertEqual(max(self.cols), 94)
if __name__ == "__main__":
    unittest.main()
