"""main.py identifier simple_good_turing profile vs RUNBOOK.md (#6382). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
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
        self.assertEqual(self.counts, Counter({1.992: 16, 2.624: 4, 2.485: 59, 2.639: 22, 2.586: 10, 2.079: 123, 2.833: 2, 2.082: 43, 1.97: 23, 2.88: 5, 1.386: 91, 2.763: 5, 2.726: 3, 2.173: 28, 2.959: 4, 2.303: 99, 2.257: 12, 2.337: 13, 2.772: 5, 1.792: 105, 3.069: 4, 2.336: 11, 3.091: 3, 0.0: 120, 2.773: 12, 2.312: 6, 2.775: 9, 2.619: 2, 1.782: 15, 2.422: 1, 2.996: 3, 2.685: 1, 2.414: 3, 1.429: 3, 1.72: 2, 2.89: 2, 2.172: 2, 2.475: 4, 2.743: 1, 2.267: 1, 2.822: 1, 3.299: 6, 2.558: 2, 2.724: 1, 1.902: 5, 2.132: 1, 1.299: 2, 2.808: 1, 2.297: 1, 3.158: 1, 2.754: 1, 2.462: 1, 2.702: 1, 2.487: 1, 3.02: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
