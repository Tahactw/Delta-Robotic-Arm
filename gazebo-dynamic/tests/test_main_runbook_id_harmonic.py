"""main.py identifier harmonic profile vs RUNBOOK.md (#4852). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def harmonic(i):
    c = list(Counter(i).values())
    return round(len(c) / sum(1 / v for v in c), 3)
class IdHarmonic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(harmonic(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.333: 19, 1.043: 4, 1.0: 639, 1.167: 10, 1.241: 13, 1.111: 52, 1.143: 33, 1.2: 25, 1.119: 5, 1.385: 3, 1.091: 29, 1.176: 6, 1.077: 12, 1.067: 13, 1.231: 5, 1.273: 2, 1.059: 3, 1.5: 3, 1.286: 3, 1.263: 1, 1.355: 1, 1.1: 1, 1.169: 6, 1.171: 2, 1.125: 1, 1.412: 5, 1.154: 1, 1.517: 1, 1.25: 1, 1.174: 1, 1.371: 1, 1.053: 1, 1.158: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
