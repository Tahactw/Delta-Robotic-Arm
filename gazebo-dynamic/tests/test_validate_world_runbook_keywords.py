"""validate_world.py keyword token counts vs RUNBOOK.md (#3230). Static text only."""
import io, keyword, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class Keywords(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = SCRIPT.read_text(encoding="utf-8")
        toks = [t.string for t in
                tokenize.generate_tokens(io.StringIO(text).readline)
                if t.type == tokenize.NAME and keyword.iskeyword(t.string)]
        cls.counts = Counter(toks)
        cls.total = len(toks)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'from': 6, 'import': 14, 'as': 4, 'class': 3, 'None': 41, 'False': 2, 'def': 17, 'return': 30, 'and': 34, 'not': 41, 'try': 7, 'except': 7, 'if': 88, 'in': 83, 'for': 60, 'elif': 3, 'else': 19, 'break': 1, 'while': 1, 'is': 20, 'or': 15, 'True': 2, 'lambda': 1, 'continue': 10, 'raise': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 510)
if __name__ == "__main__":
    unittest.main()
