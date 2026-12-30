"""main.py identifier fisher profile vs RUNBOOK.md (#5452). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def fisher(i):
    s = len(set(i)); n = len(i)
    if s >= n: return float(n)
    lo, hi = 1e-9, 1e6
    for _ in range(80):
        mid = (lo + hi) / 2
        if mid * math.log1p(n / mid) < s: lo = mid
        else: hi = mid
    return round((lo + hi) / 2, 3)
class IdFisher(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(fisher(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({5.245: 16, 75.947: 4, 6.0: 59, 7.0: 22, 14.486: 10, 4.0: 123, 10.883: 5, 14.116: 43, 9.284: 23, 16.358: 5, 2.0: 91, 23.687: 6, 19.949: 28, 19.856: 4, 5.0: 99, 26.782: 12, 34.615: 13, 13.193: 7, 3.0: 105, 27.852: 4, 7.867: 17, 11.0: 3, 1.0: 120, 8.0: 12, 28.233: 9, 10.363: 3, 5.453: 15, 18.568: 1, 10.0: 3, 10.489: 2, 43.448: 3, 3.167: 5, 9.0: 2, 5.705: 2, 10.905: 4, 7.028: 1, 33.815: 1, 27.263: 6, 23.15: 1, 3.878: 5, 7.824: 2, 2.622: 2, 10.032: 1, 15.734: 1, 12.944: 1, 8.855: 1, 53.281: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
