"""main.py identifier atkinson index vs RUNBOOK.md (#4612). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def atkinson(i):
    c = list(Counter(i).values())
    mu = sum(c) / len(c)
    ede = (sum(math.sqrt(v) for v in c) / len(c)) ** 2
    return round(1 - ede / mu, 3)
class IdAtkinson(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(atkinson(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.029: 51, 0.012: 4, 0.0: 639, 0.027: 14, 0.069: 2, 0.023: 55, 0.026: 27, 0.042: 5, 0.02: 28, 0.028: 4, 0.018: 12, 0.017: 13, 0.054: 16, 0.093: 6, 0.047: 1, 0.015: 3, 0.071: 2, 0.1: 2, 0.048: 1, 0.062: 1, 0.022: 1, 0.04: 6, 0.049: 2, 0.024: 1, 0.061: 1, 0.046: 1, 0.041: 1, 0.064: 1, 0.052: 1, 0.043: 1, 0.014: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
