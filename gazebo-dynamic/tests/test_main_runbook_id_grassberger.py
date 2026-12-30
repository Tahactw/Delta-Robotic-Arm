"""main.py identifier grassberger profile vs RUNBOOK.md (#5992). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def grassberger(i):
    c = Counter(i); vals = list(c.values()); n = len(i)
    def psi(x):
        s = -0.5772156649015329
        for k in range(1, x): s += 1 / k
        return s
    def G(v):
        if v % 2 == 0: return math.log(2) - sum(1 / (2 * k - 1) for k in range(1, v // 2 + 1))
        return -0.5772156649015329 - math.log(2) - sum(1 / (2 * k) for k in range(1, (v - 1) // 2 + 1))
    return round(psi(n) - sum(v / n * G(v) for v in vals), 3)
class IdGrassberger(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(grassberger(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.334: 16, 3.648: 4, 2.976: 59, 3.143: 22, 2.983: 10, 2.526: 123, 3.418: 2, 2.655: 43, 2.391: 23, 3.231: 5, 1.693: 91, 3.843: 5, 3.185: 3, 2.868: 28, 3.352: 4, 2.776: 99, 3.045: 12, 3.197: 13, 3.097: 5, 2.193: 105, 3.559: 4, 3.364: 11, 3.622: 3, 0.693: 120, 3.286: 12, 3.131: 6, 3.392: 9, 2.944: 2, 2.045: 15, 3.672: 1, 3.522: 3, 3.071: 1, 3.329: 3, 2.006: 3, 3.076: 2, 3.411: 2, 2.971: 2, 2.804: 4, 3.517: 1, 3.802: 1, 3.5: 1, 4.027: 7, 3.583: 2, 3.272: 1, 3.082: 5, 3.357: 1, 1.551: 2, 3.537: 1, 2.593: 1, 3.788: 1, 3.479: 1, 3.467: 1, 3.447: 1, 3.46: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
