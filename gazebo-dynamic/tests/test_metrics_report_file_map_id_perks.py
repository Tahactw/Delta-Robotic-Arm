"""metrics_report.py identifier perks profile vs FILE_MAP.md (#6204). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({1.682: 7, 1.957: 21, 1.86: 17, 1.616: 2, 1.751: 33, 2.207: 2, 1.88: 2, 2.273: 2, 1.362: 3, 0.888: 125, 1.643: 2, 2.046: 11, 1.134: 118, 2.241: 3, 1.641: 9, 1.29: 5, 2.006: 2, 1.481: 3, 0.553: 16, 1.989: 8, 2.029: 2, 1.63: 45, 1.328: 245, 1.491: 108, 2.052: 2, 2.154: 2, 1.964: 12, 2.133: 9, 2.141: 6, 1.867: 11, 2.136: 5, 2.258: 3, 1.941: 5, 2.128: 5, 1.76: 4, 2.277: 6, 1.975: 4, 1.505: 2, 1.238: 2, 1.718: 3, 0.0: 51, 1.659: 1, 1.453: 5, 1.157: 3, 0.921: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
