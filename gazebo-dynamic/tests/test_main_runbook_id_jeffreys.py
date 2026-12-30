"""main.py identifier jeffreys profile vs RUNBOOK.md (#6142). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({1.187: 16, 2.215: 4, 1.549: 87, 1.695: 35, 1.702: 10, 1.17: 146, 1.912: 2, 1.377: 142, 1.948: 5, 0.553: 93, 2.118: 5, 1.971: 3, 2.048: 4, 1.823: 25, 1.838: 5, 0.908: 120, 2.222: 4, 1.54: 11, 2.13: 3, 0.0: 120, 1.482: 6, 2.042: 9, 1.714: 2, 1.8: 1, 2.038: 4, 1.85: 1, 1.936: 5, 0.936: 3, 0.874: 2, 1.306: 2, 1.558: 4, 1.825: 1, 2.133: 1, 2.433: 6, 1.811: 2, 1.941: 1, 1.171: 5, 1.347: 1, 2.159: 1, 1.389: 1, 2.229: 1, 1.913: 1, 1.684: 1, 1.842: 1, 2.139: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
