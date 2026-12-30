"""metrics_report.py identifier skewness profile vs FILE_MAP.md (#4734). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def skewness(i):
    c = list(Counter(i).values())
    mu = sum(c) / len(c)
    var = sum((v - mu) ** 2 for v in c) / len(c)
    if var == 0:
        return 0.0
    return round((sum((v - mu) ** 3 for v in c) / len(c)) / (var ** 1.5), 3)
class IdSkewness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(skewness(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({-0.289: 7, 2.667: 11, 2.475: 17, 1.358: 2, 2.268: 13, 1.919: 2, 0.707: 16, 3.328: 2, 0.344: 3, 0.0: 561, 0.86: 2, 2.846: 8, 0.76: 3, 0.949: 9, 1.5: 138, 1.122: 3, 0.408: 8, 2.077: 2, 2.041: 26, 1.789: 53, 0.99: 2, 0.93: 2, 1.155: 10, 1.336: 11, 0.106: 5, 0.752: 3, 1.92: 5, 1.398: 3, 0.873: 4, 0.289: 1, -0.707: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
