"""validate_world.py operator token counts vs RUNBOOK.md (#3260). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class Operators(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = SCRIPT.read_text(encoding="utf-8")
        toks = [t.string for t in
                tokenize.generate_tokens(io.StringIO(text).readline)
                if t.type == tokenize.OP]
        cls.counts = Counter(toks)
        cls.total = len(toks)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'.': 298, ',': 280, '=': 145, '{': 151, '}': 151, ':': 266, '[': 76, ']': 76, '(': 348, ')': 348, '@': 3, '->': 17, '/': 31, '+=': 2, '*': 10, '==': 26, '!=': 2, '>': 3, '!': 13, '|': 2, '-': 1, '<=': 2, '<': 2, '**': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 2254)
if __name__ == "__main__":
    unittest.main()
