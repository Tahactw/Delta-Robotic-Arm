"""main.py identifier perks profile vs RUNBOOK.md (#6202). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def perks(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    a = 1 / S
    def psi(x):
        r = 0.0
        while x < 10: r -= 1 / x; x += 1
        return r + math.log(x) - 1 / (2 * x) - 1 / (12 * x * x) + 1 / (120 * x ** 4)
    return round(sum((psi(S * a + n + 1) - psi(v + a + 1)) * (v + a) / (S * a + n) for v in vals), 3)
class IdPerks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(perks(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.157: 16, 2.128: 4, 1.491: 87, 1.63: 34, 1.641: 10, 1.134: 146, 1.831: 2, 1.328: 142, 1.88: 5, 0.553: 93, 2.029: 5, 1.916: 3, 1.975: 4, 1.751: 25, 1.776: 5, 0.888: 120, 2.141: 4, 1.481: 11, 2.046: 3, 0.0: 120, 1.403: 6, 1.964: 9, 1.659: 2, 1.718: 1, 1.957: 4, 1.795: 1, 1.86: 5, 0.921: 3, 0.85: 2, 1.238: 2, 1.505: 4, 1.759: 1, 1.635: 1, 2.052: 1, 2.342: 6, 1.736: 2, 1.867: 1, 1.138: 5, 1.29: 1, 2.099: 1, 1.346: 1, 2.154: 1, 1.829: 1, 1.616: 1, 1.783: 1, 2.061: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
