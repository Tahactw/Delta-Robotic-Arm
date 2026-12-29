"""main.py identifier panzeri_treves profile vs RUNBOOK.md (#5962). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def panzeri_treves(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    H = -sum((v / n) * math.log(v / n) for v in vals)
    return round(H + (S - 1) / (2 * n) + (S * S - 1) / (12 * n * n), 3)
class IdPanzeriTreves(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(panzeri_treves(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.614: 16, 2.952: 4, 2.289: 59, 2.456: 22, 2.272: 10, 1.839: 123, 2.365: 2, 1.95: 43, 1.682: 23, 2.518: 5, 1.006: 91, 2.713: 5, 2.464: 3, 2.165: 28, 2.64: 4, 2.089: 99, 2.344: 12, 2.497: 13, 2.381: 5, 1.506: 105, 2.85: 4, 1.991: 11, 2.935: 3, 0.0: 120, 2.599: 12, 1.895: 6, 2.686: 9, 2.227: 2, 1.331: 15, 2.376: 1, 2.835: 3, 2.351: 1, 2.631: 3, 1.282: 3, 1.177: 2, 2.724: 2, 1.668: 2, 2.091: 4, 2.307: 1, 2.098: 1, 2.795: 1, 3.02: 6, 2.334: 2, 2.565: 1, 1.517: 5, 1.802: 1, 0.831: 2, 2.578: 1, 1.876: 1, 2.742: 1, 2.405: 1, 2.174: 1, 2.292: 1, 2.749: 1, 2.75: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
