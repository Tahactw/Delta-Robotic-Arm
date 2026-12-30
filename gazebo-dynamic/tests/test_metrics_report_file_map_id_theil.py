"""metrics_report.py identifier theil entropy index vs FILE_MAP.md (#4644). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def theil(i):
    c = list(Counter(i).values())
    mu = sum(c) / len(c)
    return round(sum((v / mu) * math.log(v / mu) for v in c) / len(c), 3)
class IdTheil(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(theil(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.052: 7, 0.031: 11, 0.033: 17, 0.112: 2, 0.036: 10, 0.042: 2, 0.059: 17, 0.023: 2, 0.086: 5, 0.0: 546, 0.1: 2, 0.029: 8, 0.081: 3, 0.057: 24, 0.134: 5, 0.115: 3, 0.06: 8, 0.093: 2, 0.04: 26, 0.044: 53, 0.116: 2, 0.049: 131, 0.054: 10, 0.051: 11, 0.063: 5, 0.109: 3, 0.098: 5, 0.097: 3, 0.058: 4, 0.223: 2, 0.106: 3, 0.124: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
