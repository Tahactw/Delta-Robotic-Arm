"""metrics_report.py identifier winsorized profile vs FILE_MAP.md (#4824). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({1.571: 9, 1.1: 11, 1.111: 17, 1.429: 3, 1.125: 10, 1.154: 2, 1.333: 21, 1.0: 556, 1.8: 3, 1.462: 3, 1.286: 9, 1.4: 16, 1.5: 18, 1.182: 2, 1.143: 26, 1.167: 48, 1.545: 2, 1.417: 2, 1.2: 131, 1.25: 13, 1.222: 11, 1.909: 5, 1.846: 3, 1.3: 9, 1.6: 2, 1.667: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
