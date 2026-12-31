"""make_assets.py identifier grassberger profile vs RUNBOOK.md (#5993). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({2.776: 15, 2.526: 44, 2.045: 4, 2.193: 24, 3.143: 2, 0.693: 8, 2.868: 7, 3.286: 4, 2.971: 2, 2.655: 3, 1.693: 19, 2.976: 1, 3.672: 4, 1.551: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
