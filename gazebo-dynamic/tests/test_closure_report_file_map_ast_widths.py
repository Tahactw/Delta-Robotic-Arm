"""closure_report.py AST col-span widths vs FILE_MAP.md (#3714). Static AST."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class AstWidths(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.widths = Counter(
            x.end_col_offset - x.col_offset for x in ast.walk(tree)
            if getattr(x, "end_col_offset", None) is not None)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_widths_exact(self):
        self.assertEqual(self.widths, Counter({3: 85, 34: 3, 15: 13, 10: 37, 11: 31, 14: 12, 9: 20, 21: 5, 71: 2, 5: 78, 17: 13, 29: 6, 12: 29, 37: 10, 16: 20, 20: 7, 8: 20, 4: 72, 7: 35, 2: 32, 6: 65, 65: 6, 48: 3, 24: 7, 41: 2, 22: 15, 67: 5, 1: 41, 55: 5, 59: 1, 13: 17, 28: 7, 25: 12, 39: 4, 74: 2, 77: 2, 52: 3, 27: 4, 38: 3, 44: 5, 63: 1, 49: 2, 33: 5, 53: 1, 57: 5, 30: 3, 35: 1, 19: 11, 60: 4, 23: 8, -6: 1, 47: 1, 31: 7, 18: 10, 26: 5, 32: 4, 64: 5, 56: 1, 58: 2, 42: 1, 45: 1, -11: 1, 40: 2, 70: 1, -5: 1, -17: 1, -18: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.widths.values()), 825)
        self.assertEqual(max(self.widths), 77)
if __name__ == "__main__":
    unittest.main()
