"""closure_report.py newline/NL tokens vs FILE_MAP.md (#3414). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class NewlineTokens(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = SCRIPT.read_text(encoding="utf-8")
        toks = list(tokenize.generate_tokens(io.StringIO(text).readline))
        cls.counts = Counter(tokenize.tok_name[t.type] for t in toks
                             if t.type in (tokenize.NEWLINE, tokenize.NL))
        cls.total = sum(cls.counts.values())
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'NL': 50, 'NEWLINE': 115}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 165)
if __name__ == "__main__":
    unittest.main()
