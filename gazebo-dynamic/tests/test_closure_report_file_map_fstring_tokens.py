"""closure_report.py f-string structure vs FILE_MAP.md (#3444). Static AST/text only.

AST JoinedStr/FormattedValue counts are used instead of tokenize
FSTRING_* tokens, which only exist from Python 3.12.
"""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class FstringTokens(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        js = [x for x in ast.walk(tree) if isinstance(x, ast.JoinedStr)]
        cls.part_counts = Counter(len(x.values) for x in js)
        cls.joined = len(js)
        cls.formatted = sum(1 for x in ast.walk(tree)
                            if isinstance(x, ast.FormattedValue))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_part_counts_exact(self):
        self.assertEqual(self.part_counts, Counter({11: 2, 2: 3, 7: 1, 5: 4, 4: 1, 1: 19, 6: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_totals(self):
        self.assertEqual(self.joined, 31)
        self.assertEqual(self.formatted, 31)
if __name__ == "__main__":
    unittest.main()
