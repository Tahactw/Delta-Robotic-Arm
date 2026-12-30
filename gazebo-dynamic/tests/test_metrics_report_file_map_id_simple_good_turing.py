"""metrics_report.py identifier simple_good_turing profile vs FILE_MAP.md (#6384). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({2.45: 7, 2.487: 11, 2.414: 17, 2.462: 2, 2.337: 10, 2.909: 2, 2.88: 2, 2.747: 2, 2.119: 3, 1.792: 113, 2.604: 2, 2.557: 8, 2.079: 118, 3.196: 3, 2.586: 9, 2.132: 5, 2.908: 2, 2.336: 3, 1.299: 10, 2.99: 8, 2.763: 2, 2.639: 25, 2.303: 126, 2.257: 20, 2.173: 39, 2.485: 69, 2.949: 2, 3.158: 2, 1.782: 12, 2.996: 7, 2.775: 12, 2.866: 9, 3.069: 6, 2.724: 11, 2.626: 5, 3.045: 3, 2.773: 23, 2.703: 5, 3.178: 5, 2.664: 4, 2.082: 119, 2.923: 3, 2.95: 6, 2.959: 4, 3.091: 3, 2.475: 2, 2.172: 2, 1.386: 6, 2.422: 3, 0.0: 51, 2.619: 1, 2.246: 5, 1.992: 3, 1.429: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
