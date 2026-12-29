"""validate_world.py indent/dedent tokens vs RUNBOOK.md (#3383). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.widths, Counter({4: 11, 8: 35, 12: 54, 16: 27, 20: 10, 24: 2, 28: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_totals(self):
        self.assertEqual(self.indent_total, 140)
        self.assertEqual(self.dedent_total, 140)
if __name__ == "__main__":
    unittest.main()
