"""main.py identifier dispersion profile vs RUNBOOK.md (#5272). Static."""
import ast, statistics, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def dispersion(i):
    c = list(Counter(i).values())
    return round(statistics.pvariance(c) / statistics.mean(c), 3)
class IdDispersion(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(dispersion(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.167: 43, 0.071: 4, 0.0: 639, 0.159: 13, 0.587: 2, 0.133: 55, 0.15: 27, 0.299: 5, 0.119: 28, 0.162: 4, 0.107: 12, 0.097: 13, 0.17: 5, 0.389: 11, 0.833: 6, 0.171: 3, 0.35: 1, 0.089: 3, 0.533: 2, 0.9: 2, 0.333: 1, 0.452: 1, 0.126: 1, 0.267: 6, 0.352: 2, 0.141: 1, 0.393: 5, 0.457: 1, 0.382: 1, 0.278: 1, 0.479: 1, 0.371: 1, 0.298: 1, 0.082: 1, 0.156: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
