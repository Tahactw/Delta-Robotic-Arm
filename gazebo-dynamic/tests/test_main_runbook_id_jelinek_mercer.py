"""main.py identifier jelinek_mercer profile vs RUNBOOK.md (#6292). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def jelinek_mercer(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    lam = 0.1
    ps = [(1 - lam) * v / n + lam / S for v in vals]
    return round(-sum(p * math.log(p) for p in ps), 3)
class IdJelinekMercer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(jelinek_mercer(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.341: 16, 2.463: 4, 1.792: 59, 1.946: 22, 1.9: 10, 1.386: 123, 2.072: 2, 1.57: 43, 1.342: 23, 2.149: 5, 0.693: 91, 2.321: 6, 2.154: 3, 1.756: 28, 2.256: 4, 1.609: 99, 1.913: 12, 2.05: 13, 2.031: 5, 1.099: 105, 2.441: 4, 1.698: 11, 2.398: 3, 0.0: 120, 2.079: 12, 1.618: 6, 2.263: 9, 1.898: 2, 1.051: 15, 1.991: 1, 2.303: 3, 2.034: 1, 2.17: 3, 1.064: 3, 0.978: 2, 2.197: 2, 1.426: 2, 1.744: 4, 1.998: 1, 1.844: 1, 2.36: 1, 2.638: 6, 1.992: 2, 2.155: 1, 1.298: 5, 1.499: 1, 0.647: 2, 1.561: 1, 2.415: 1, 2.083: 1, 1.855: 1, 2.008: 1, 2.277: 1, 2.352: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
