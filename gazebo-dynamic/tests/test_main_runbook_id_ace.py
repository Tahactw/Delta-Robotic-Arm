"""main.py identifier ace profile vs RUNBOOK.md (#5662). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def ace(i):
    c = Counter(i); vals = list(c.values())
    rare = [v for v in vals if v <= 10]; S = len(c)
    if not rare: return float(S)
    Srare = len(rare); Sab = S - Srare; nrare = sum(rare)
    if nrare == 0: return float(S)
    f1 = vals.count(1); C = 1 - f1 / nrare
    if C <= 0: return float(S)
    num = sum(k * (k - 1) * vals.count(k) for k in range(1, 11))
    gamma = max(Srare / C * num / (nrare * (nrare - 1)) - 1, 0) if nrare > 1 else 0
    return round(Sab + Srare / C + f1 / C * gamma, 3)
class IdAce(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(ace(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({6.0: 90, 78.0: 4, 7.0: 22, 15.75: 10, 4.0: 123, 19.788: 2, 15.0: 43, 10.0: 26, 18.0: 5, 2.0: 91, 39.717: 5, 12.6: 3, 21.0: 28, 21.667: 4, 5.0: 99, 28.0: 12, 36.0: 13, 14.667: 5, 3.0: 107, 30.0: 13, 12.24: 11, 11.0: 3, 1.0: 120, 8.0: 12, 27.562: 6, 11.667: 2, 44.815: 1, 12.0: 5, 45.0: 3, 3.75: 3, 6.667: 2, 9.0: 2, 19.143: 2, 14.048: 1, 11.182: 1, 35.75: 1, 34.62: 6, 21.296: 2, 24.75: 1, 5.787: 5, 17.889: 1, 13.75: 1, 8.75: 1, 19.636: 1, 27.083: 1, 16.444: 1, 11.556: 1, 55.0: 1, 25.667: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
