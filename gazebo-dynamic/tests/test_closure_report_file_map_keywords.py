"""closure_report.py keyword token counts vs FILE_MAP.md (#3231). Static text only."""
import io, keyword, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({'from': 1, 'import': 9, 'def': 9, 'if': 13, 'not': 4, 'raise': 3, 'return': 15, 'for': 8, 'in': 10, 'else': 2, 'with': 2, 'as': 3, 'is': 1, 'None': 3, 'or': 3, 'lambda': 1, 'assert': 7, 'try': 1, 'except': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 96)
if __name__ == "__main__":
    unittest.main()
