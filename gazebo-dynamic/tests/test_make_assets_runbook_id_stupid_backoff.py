"""make_assets.py identifier stupid_backoff profile vs RUNBOOK.md (#6353). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({2.208: 15, 1.985: 44, 1.655: 4, 1.697: 24, 2.544: 2, 0.0: 8, 2.359: 7, 2.678: 4, 2.048: 2, 2.173: 3, 1.291: 19, 2.39: 1, 2.602: 4, 1.251: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
