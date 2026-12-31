"""main.py identifier arithmetic_coding profile vs RUNBOOK.md (#6442). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({0.418: 16, 0.582: 4, 0.553: 59, 0.567: 22, 0.508: 10, 0.504: 123, 0.48: 3, 0.493: 43, 0.457: 23, 0.515: 5, 0.347: 91, 0.538: 11, 0.478: 3, 0.518: 28, 0.527: 4, 0.534: 99, 0.536: 12, 0.55: 13, 0.501: 5, 0.453: 105, 0.546: 4, 0.461: 12, 0.597: 3, 0.0: 120, 0.578: 12, 0.463: 6, 0.547: 9, 0.483: 2, 0.398: 15, 0.525: 1, 0.592: 3, 0.56: 3, 0.355: 3, 0.358: 2, 0.586: 2, 0.432: 2, 0.487: 4, 0.481: 1, 0.442: 1, 0.556: 1, 0.502: 2, 0.537: 2, 0.387: 5, 0.46: 1, 0.288: 2, 0.45: 1, 0.459: 1, 0.5: 1, 0.498: 1, 0.484: 1, 0.569: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
