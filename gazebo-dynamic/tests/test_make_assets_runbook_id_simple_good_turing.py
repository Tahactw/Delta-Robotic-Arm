"""make_assets.py identifier simple_good_turing profile vs RUNBOOK.md (#6383). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def simple_good_turing(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    freq = Counter(vals); p0 = freq.get(1, 0) / n
    ps = []
    for v in vals:
        Nr = freq[v]; Nr1 = freq.get(v + 1, 0)
        rstar = (v + 1) * Nr1 / Nr if Nr1 else v * (1 - p0)
        ps.append((1 - p0) * rstar / n if rstar else v / n)
    ps += [p0 / S] * S
    t = sum(ps); ps = [p / t for p in ps if p > 0]
    return round(-sum(p * math.log(p) for p in ps), 3)
class IdSimpleGoodTuring(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(simple_good_turing(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.303: 15, 2.079: 44, 1.782: 4, 1.792: 24, 2.639: 2, 0.0: 8, 2.173: 7, 2.773: 4, 2.172: 2, 2.082: 3, 1.386: 19, 2.485: 1, 2.422: 4, 1.299: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
