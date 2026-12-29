"""log_triage.py f-string structure vs RUNBOOK.md (#3442). Static AST/text only.

AST JoinedStr/FormattedValue counts are used instead of tokenize
FSTRING_* tokens, which only exist from Python 3.12.
"""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.part_counts, Counter({13: 2, 12: 1, 5: 1, 8: 2, 2: 9, 3: 6, 15: 1, 4: 2, 6: 3, 1: 20, 18: 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_totals(self):
        self.assertEqual(self.joined, 48)
        self.assertEqual(self.formatted, 76)
if __name__ == "__main__":
    unittest.main()
