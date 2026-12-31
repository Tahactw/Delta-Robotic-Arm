"""metrics_report.py identifier jeffreys profile vs FILE_MAP.md (#6144). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def jeffreys(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    a = 0.5
    def psi(x):
        r = 0.0
        while x < 10: r -= 1 / x; x += 1
        return r + math.log(x) - 1 / (2 * x) - 1 / (12 * x * x) + 1 / (120 * x ** 4)
    return round(sum((psi(S * a + n + 1) - psi(v + a + 1)) * (v + a) / (S * a + n) for v in vals), 3)
class IdJeffreys(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(jeffreys(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.729: 7, 2.038: 18, 1.936: 17, 1.684: 2, 1.823: 33, 2.295: 2, 1.948: 2, 2.365: 2, 1.399: 3, 0.908: 125, 1.702: 11, 2.13: 13, 1.17: 118, 2.313: 3, 1.347: 5, 2.067: 2, 1.54: 3, 0.553: 16, 2.057: 8, 2.118: 2, 1.695: 45, 1.377: 245, 1.549: 108, 2.229: 2, 2.042: 12, 2.217: 9, 2.222: 6, 1.941: 11, 2.185: 5, 2.322: 3, 2.026: 5, 2.215: 5, 1.828: 4, 2.036: 3, 2.367: 6, 2.048: 4, 1.558: 2, 1.306: 2, 1.8: 3, 0.0: 51, 1.714: 1, 1.521: 5, 1.187: 3, 0.936: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
