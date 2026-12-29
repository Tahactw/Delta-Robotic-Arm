"""closure_report.py indent/dedent tokens vs FILE_MAP.md (#3384). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class IndentTokens(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = SCRIPT.read_text(encoding="utf-8")
        toks = list(tokenize.generate_tokens(io.StringIO(text).readline))
        ind = [t.string for t in toks if t.type == tokenize.INDENT]
        cls.widths = Counter(len(x) for x in ind)
        cls.indent_total = len(ind)
        cls.dedent_total = sum(1 for t in toks
                               if t.type == tokenize.DEDENT)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_widths_exact(self):
        self.assertEqual(self.widths, Counter({4: 10, 8: 14, 12: 6, 16: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_totals(self):
        self.assertEqual(self.indent_total, 31)
        self.assertEqual(self.dedent_total, 31)
if __name__ == "__main__":
    unittest.main()
