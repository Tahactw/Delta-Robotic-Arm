"""log_triage.py keyword token counts vs RUNBOOK.md (#3229). Static text only."""
import io, keyword, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.counts, Counter({'from': 8, 'import': 11, 'class': 3, 'None': 24, 'def': 15, 'return': 13, 'True': 3, 'for': 29, 'in': 32, 'if': 49, 'not': 17, 'or': 4, 'raise': 14, 'try': 5, 'except': 5, 'elif': 1, 'as': 5, 'and': 14, 'is': 6, 'with': 2, 'else': 16, 'False': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 277)
if __name__ == "__main__":
    unittest.main()
