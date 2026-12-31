"""metrics_report.py identifier grassberger profile vs FILE_MAP.md (#5994). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({2.921: 7, 3.447: 11, 3.329: 17, 3.479: 2, 3.197: 10, 3.688: 2, 3.231: 2, 3.816: 2, 3.149: 3, 2.193: 113, 3.408: 2, 3.552: 8, 2.526: 118, 3.834: 3, 2.983: 9, 3.357: 5, 3.302: 2, 3.364: 3, 1.551: 10, 3.323: 8, 3.843: 2, 3.143: 25, 2.776: 126, 3.045: 20, 2.868: 39, 2.976: 69, 4.024: 2, 3.788: 2, 2.045: 12, 3.522: 7, 3.392: 12, 3.598: 9, 3.559: 6, 3.272: 11, 3.883: 5, 4.103: 3, 3.286: 23, 3.764: 5, 3.713: 5, 3.137: 4, 2.655: 119, 3.705: 3, 3.77: 6, 3.352: 4, 3.622: 3, 2.804: 2, 2.971: 2, 1.693: 6, 3.672: 3, 0.693: 51, 2.944: 1, 3.474: 5, 2.334: 3, 2.006: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
