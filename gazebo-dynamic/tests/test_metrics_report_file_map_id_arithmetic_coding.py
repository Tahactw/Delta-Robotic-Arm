"""metrics_report.py identifier arithmetic_coding profile vs FILE_MAP.md (#6444). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def arithmetic_coding(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    ll_ml = sum(v * math.log(v / n) for v in vals)
    seen = Counter(); ll_kt = 0.0
    for ch in i:
        ll_kt += math.log((seen[ch] + 0.5) / (sum(seen.values()) + 0.5 * S)); seen[ch] += 1
    return round((ll_ml - ll_kt) / n, 3)
class IdArithmeticCoding(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(arithmetic_coding(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.46: 12, 0.569: 13, 0.56: 17, 0.484: 2, 0.55: 10, 0.515: 2, 0.591: 2, 0.404: 3, 0.453: 113, 0.461: 5, 0.576: 8, 0.504: 118, 0.497: 3, 0.508: 9, 0.492: 2, 0.288: 10, 0.509: 8, 0.538: 2, 0.567: 25, 0.534: 126, 0.536: 20, 0.518: 39, 0.553: 69, 0.49: 2, 0.5: 2, 0.398: 12, 0.592: 7, 0.547: 12, 0.563: 9, 0.546: 6, 0.537: 11, 0.438: 5, 0.443: 3, 0.578: 23, 0.528: 5, 0.601: 5, 0.524: 4, 0.493: 119, 0.51: 3, 0.575: 6, 0.527: 4, 0.597: 3, 0.487: 2, 0.432: 2, 0.347: 6, 0.525: 3, 0.0: 51, 0.483: 1, 0.489: 5, 0.418: 3, 0.355: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
