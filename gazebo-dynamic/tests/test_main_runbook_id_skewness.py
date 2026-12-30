"""main.py identifier skewness profile vs RUNBOOK.md (#4732). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({0.0: 658, 3.015: 4, 0.949: 10, 1.75: 2, 1.5: 55, 1.155: 27, 0.707: 26, 2.077: 5, -0.224: 3, 1.789: 34, 0.873: 4, 2.041: 12, 2.268: 14, 0.516: 5, 1.122: 11, 0.289: 2, 2.475: 3, -0.707: 3, 1.061: 1, 0.589: 1, 1.65: 1, 1.607: 6, 1.564: 2, 1.336: 2, 0.493: 5, 1.294: 1, 0.408: 1, 0.93: 1, 1.358: 1, 0.66: 1, 2.667: 1, 1.021: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
