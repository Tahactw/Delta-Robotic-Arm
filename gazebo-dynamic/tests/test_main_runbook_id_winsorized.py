"""main.py identifier winsorized profile vs RUNBOOK.md (#4822). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def winsorized(i):
    c = sorted(Counter(i).values())
    n = len(c)
    lo = c[int(0.1 * n)]
    hi = c[min(n - 1, int(0.9 * n))]
    clipped = [min(max(v, lo), hi) for v in c]
    return round(sum(clipped) / n, 3)
class IdWinsorized(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(winsorized(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.5: 37, 1.0: 643, 1.286: 10, 1.556: 5, 1.2: 52, 1.25: 28, 1.333: 24, 1.182: 6, 1.167: 28, 1.3: 4, 1.143: 12, 1.125: 13, 1.375: 7, 1.429: 3, 1.111: 3, 1.667: 5, 1.6: 2, 1.714: 1, 1.267: 6, 1.222: 1, 1.75: 5, 1.4: 2, 1.636: 1, 1.417: 1, 1.444: 1, 1.625: 1, 1.1: 1, 1.273: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
