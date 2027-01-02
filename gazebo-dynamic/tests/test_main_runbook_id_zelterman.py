"""main.py identifier zelterman profile vs RUNBOOK.md (#5722). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def zelterman(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    f1 = vals.count(1); f2 = vals.count(2)
    if f1 == 0: return float(S)
    lam = 1 - 2 * f2 / f1
    if lam <= 0: return float(S)
    return round(S / (1 - math.exp(-lam)), 3)
class IdZelterman(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(zelterman(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({4.0: 21, 21.476: 4, 9.492: 65, 11.074: 22, 38.617: 10, 6.328: 123, 31.75: 2, 12.707: 43, 14.111: 23, 9.0: 8, 3.164: 91, 20.349: 5, 13.298: 28, 75.119: 4, 7.91: 102, 14.386: 12, 15.672: 13, 8.0: 7, 4.746: 107, 42.333: 4, 15.249: 11, 17.402: 3, 1.582: 120, 12.656: 13, 25.415: 9, 7.0: 2, 3.0: 18, 15.82: 3, 17.057: 3, 14.238: 3, 6.0: 4, 44.133: 1, 17.79: 1, 25.807: 1, 41.066: 6, 16.441: 2, 25.82: 1, 2.0: 2, 11.0: 1, 5.0: 1, 12.0: 1, 15.515: 1, 18.499: 1, 49.729: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
