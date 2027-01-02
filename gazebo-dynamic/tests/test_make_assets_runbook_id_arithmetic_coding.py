"""make_assets.py identifier arithmetic_coding profile vs RUNBOOK.md (#6443). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({0.534: 15, 0.504: 44, 0.398: 4, 0.453: 24, 0.567: 2, 0.0: 8, 0.518: 7, 0.578: 4, 0.432: 2, 0.493: 3, 0.347: 19, 0.553: 1, 0.525: 4, 0.288: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
