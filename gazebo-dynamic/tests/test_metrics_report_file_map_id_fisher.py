"""metrics_report.py identifier fisher profile vs FILE_MAP.md (#5454). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({8.286: 9, 53.281: 11, 43.448: 17, 10.363: 3, 34.615: 10, 46.48: 2, 16.358: 2, 102.613: 2, 4.632: 3, 3.0: 113, 64.114: 8, 4.0: 118, 16.099: 3, 14.486: 9, 7.824: 5, 13.112: 2, 7.867: 3, 2.622: 10, 15.649: 11, 23.687: 2, 7.0: 25, 5.0: 126, 26.782: 20, 19.949: 39, 6.0: 69, 13.488: 2, 15.734: 2, 5.453: 12, 10.0: 7, 28.233: 12, 39.898: 9, 27.852: 6, 23.15: 11, 9.332: 5, 10.915: 3, 8.0: 23, 19.856: 9, 12.0: 5, 18.568: 7, 14.116: 119, 53.563: 6, 11.0: 3, 10.905: 7, 5.705: 2, 2.0: 6, 1.0: 51, 5.245: 3, 3.167: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
