"""main.py identifier stupid_backoff profile vs RUNBOOK.md (#6352). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def stupid_backoff(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    a = 0.4
    ps = [v / n if v > 0 else a / S for v in vals] + [a / S] * S
    t = sum(ps); ps = [p / t for p in ps]
    return round(-sum(p * math.log(p) for p in ps), 3)
class IdStupidBackoff(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(stupid_backoff(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.944: 16, 3.064: 4, 2.39: 59, 2.544: 22, 2.504: 10, 1.985: 123, 2.687: 2, 2.173: 43, 1.946: 23, 2.753: 5, 1.291: 91, 2.93: 5, 2.757: 3, 2.359: 28, 2.86: 4, 2.208: 99, 2.516: 12, 2.652: 13, 2.635: 5, 1.697: 105, 3.045: 4, 2.308: 11, 2.996: 3, 0.0: 120, 2.678: 12, 2.24: 6, 2.866: 9, 2.502: 2, 1.655: 15, 2.602: 1, 2.901: 3, 2.637: 1, 2.772: 3, 1.666: 3, 1.591: 2, 2.795: 2, 2.048: 2, 2.348: 4, 2.606: 1, 2.454: 1, 2.963: 1, 3.246: 6, 2.601: 2, 2.759: 1, 1.907: 5, 2.112: 1, 1.251: 2, 2.928: 1, 2.165: 1, 3.022: 1, 2.696: 1, 2.465: 1, 2.615: 1, 2.879: 1, 2.956: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
