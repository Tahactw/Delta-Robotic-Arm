"""closure_report.py AST col_offset distribution vs FILE_MAP.md (#3684). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class AstColumns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.cols = Counter(x.col_offset for x in ast.walk(tree)
                           if hasattr(x, "col_offset"))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_cols_exact(self):
        self.assertEqual(self.cols, Counter({0: 23, 23: 18, 7: 20, 9: 6, 4: 102, 51: 5, 63: 3, 29: 10, 31: 10, 30: 15, 64: 2, 19: 17, 43: 11, 3: 2, 15: 44, 36: 20, 8: 53, 14: 23, 11: 60, 10: 12, 35: 5, 12: 37, 17: 16, 16: 18, 13: 15, 45: 5, 27: 21, 24: 19, 44: 10, 28: 9, 34: 12, 41: 6, 21: 13, 26: 8, 22: 11, 47: 4, 20: 14, 38: 8, 49: 8, 53: 4, 18: 21, 54: 5, 59: 3, 25: 12, 37: 14, 50: 4, 32: 6, 52: 3, 33: 5, 39: 3, 42: 7, 60: 3, 66: 2, 40: 5, 55: 4, 68: 2, 77: 1, 46: 5, 65: 3, 48: 4, 57: 3, 56: 3, 67: 1, 69: 2, 62: 1, 61: 3, 58: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.cols.values()), 825)
        self.assertEqual(max(self.cols), 77)
if __name__ == "__main__":
    unittest.main()
