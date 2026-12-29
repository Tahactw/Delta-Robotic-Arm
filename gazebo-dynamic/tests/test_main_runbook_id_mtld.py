"""main.py identifier mtld profile vs RUNBOOK.md (#5392). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def mtld(i):
    factors = 0.0; types = set(); tokens = 0
    for ch in i:
        types.add(ch); tokens += 1
        if tokens and len(types) / tokens <= 0.72:
            factors += 1; types = set(); tokens = 0
    if tokens:
        ttr = len(types) / tokens
        factors += (1 - ttr) / (1 - 0.72) if ttr < 1 else 0
    return round(len(i) / factors, 3) if factors else float(len(i))
class IdMtld(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(mtld(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({6.0: 79, 47.32: 4, 7.0: 46, 11.34: 6, 4.0: 132, 14.0: 6, 10.08: 39, 13.44: 5, 2.0: 91, 18.293: 5, 13.72: 28, 15.773: 4, 5.0: 105, 17.92: 12, 22.68: 13, 11.0: 8, 3.0: 107, 21.0: 4, 9.0: 23, 1.0: 120, 8.0: 16, 12.0: 12, 10.0: 7, 4.48: 6, 28.0: 3, 5.015: 2, 23.66: 1, 20.0: 6, 16.94: 1, 3.5: 5, 11.293: 2, 9.509: 1, 13.0: 1, 6.5: 1, 33.88: 1, 9.27: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
