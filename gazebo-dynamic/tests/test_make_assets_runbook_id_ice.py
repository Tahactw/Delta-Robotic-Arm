"""make_assets.py identifier ice profile vs RUNBOOK.md (#5693). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def ice(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    Sinf = sum(1 for v in vals if v <= 10)
    Sfreq = S - Sinf; n_inf = sum(v for v in vals if v <= 10)
    if n_inf == 0: return float(S)
    Q1 = vals.count(1); C = 1 - Q1 / n_inf
    if C <= 0: return float(S)
    num = sum(k * (k - 1) * vals.count(k) for k in range(1, 11))
    gamma = max(Sinf / C * num / (n_inf * (n_inf - 1)) - 1, 0) if n_inf > 1 else 0
    return round(Sfreq + Sinf / C + Q1 / C * gamma, 3)
class IdIce(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(ice(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({5.0: 15, 4.0: 44, 6.0: 5, 3.0: 25, 7.0: 2, 1.0: 8, 21.0: 7, 8.0: 4, 19.143: 2, 15.0: 3, 2.0: 19, 44.815: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
