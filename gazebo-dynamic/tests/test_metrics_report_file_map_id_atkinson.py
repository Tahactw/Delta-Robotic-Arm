"""metrics_report.py identifier atkinson index vs FILE_MAP.md (#4614). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({0.027: 16, 0.014: 11, 0.015: 17, 0.052: 2, 0.017: 10, 0.019: 2, 0.029: 40, 0.011: 2, 0.044: 8, 0.0: 546, 0.048: 2, 0.013: 8, 0.039: 3, 0.061: 5, 0.054: 6, 0.042: 2, 0.018: 26, 0.02: 48, 0.055: 2, 0.041: 2, 0.023: 136, 0.026: 10, 0.024: 11, 0.033: 5, 0.045: 3, 0.028: 4, 0.1: 2, 0.047: 3, 0.056: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
