"""log_triage.py operator token counts vs RUNBOOK.md (#3259). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.counts, Counter({',': 192, '=': 166, '(': 255, ')': 255, '+': 20, ':': 156, '@': 3, '[': 64, ']': 64, '->': 15, '.': 178, '<=': 2, '{': 80, '}': 80, '!': 6, '>': 6, '<': 2, '+=': 2, '-': 6, '>=': 2, '==': 25, '*': 18, '/': 6, '**': 2}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 1605)
if __name__ == "__main__":
    unittest.main()
