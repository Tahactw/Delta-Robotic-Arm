"""closure_report.py operator token counts vs FILE_MAP.md (#3261). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({'=': 42, '(': 91, ':': 72, '[': 34, ']': 34, ',': 45, ')': 91, '->': 9, '==': 7, '/': 3, '*': 3, '-': 6, '.': 46, '+': 3, '{': 37, '>': 2, '}': 37, '+=': 2, '<': 3, '|': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 568)
if __name__ == "__main__":
    unittest.main()
