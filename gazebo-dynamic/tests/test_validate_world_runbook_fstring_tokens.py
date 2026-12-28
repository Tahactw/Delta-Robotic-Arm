"""validate_world.py f-string structure vs RUNBOOK.md (#3443). Static AST/text only.

AST JoinedStr/FormattedValue counts are used instead of tokenize
FSTRING_* tokens, which only exist from Python 3.12.
"""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.part_counts, Counter({5: 4, 3: 14, 14: 1, 4: 7, 2: 7, 8: 2, 7: 1, 6: 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_totals(self):
        self.assertEqual(self.joined, 38)
        self.assertEqual(self.formatted, 80)
if __name__ == "__main__":
    unittest.main()
