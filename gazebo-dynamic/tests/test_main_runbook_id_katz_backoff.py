"""main.py identifier katz_backoff profile vs RUNBOOK.md (#6322). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def katz_backoff(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    d = 0.5; alpha = 1 - d * S / n
    ps = [max(v - d, 0) / n + (1 - alpha) / S for v in vals]
    return round(-sum(p * math.log(p) for p in ps if p > 0), 3)
class IdKatzBackoff(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(katz_backoff(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.33: 16, 2.458: 4, 1.792: 59, 1.946: 22, 1.889: 10, 1.386: 125, 2.045: 2, 1.561: 43, 1.332: 23, 2.138: 5, 0.693: 91, 2.305: 5, 2.144: 3, 1.748: 28, 2.245: 4, 1.609: 99, 1.906: 12, 2.043: 13, 2.02: 5, 1.099: 105, 2.431: 4, 1.677: 11, 2.398: 3, 0.0: 120, 2.079: 12, 1.581: 6, 2.254: 9, 1.887: 2, 1.04: 15, 1.973: 1, 2.303: 4, 2.023: 1, 2.164: 3, 1.055: 3, 0.95: 2, 2.197: 2, 1.733: 4, 1.979: 1, 1.82: 1, 2.352: 1, 2.623: 6, 1.972: 2, 2.146: 1, 1.277: 5, 1.475: 1, 0.637: 2, 1.55: 1, 2.399: 1, 2.058: 1, 1.834: 1, 1.992: 1, 2.272: 1, 2.342: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
