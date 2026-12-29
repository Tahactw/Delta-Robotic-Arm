"""make_assets.py identifier fisher profile vs RUNBOOK.md (#5453). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({5.0: 15, 4.0: 44, 5.453: 4, 3.0: 24, 7.0: 2, 1.0: 8, 19.949: 7, 8.0: 4, 5.705: 2, 14.116: 3, 2.0: 19, 6.0: 1, 18.568: 4, 2.622: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
