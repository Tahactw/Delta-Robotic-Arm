"""main.py identifier simpson profile vs RUNBOOK.md (#5542). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def simpson(i):
    c = Counter(i); n = len(i)
    return round(1 / sum((v / n) ** 2 for v in c.values()), 3)
class IdSimpson(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(simpson(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({3.6: 16, 11.267: 4, 6.0: 59, 7.0: 22, 6.231: 10, 4.0: 123, 6.533: 2, 4.5: 43, 3.571: 23, 8.0: 17, 2.0: 91, 8.909: 5, 8.167: 3, 5.444: 28, 8.895: 4, 5.0: 99, 6.4: 12, 7.364: 13, 7.118: 5, 3.0: 105, 10.714: 4, 4.765: 11, 11.0: 3, 1.0: 120, 3.857: 6, 9.0: 11, 6.25: 3, 2.667: 15, 10.0: 3, 7.2: 1, 8.333: 3, 2.778: 3, 2.273: 2, 3.2: 2, 5.333: 4, 6.545: 1, 5.538: 1, 9.941: 1, 12.5: 6, 6.368: 2, 8.067: 1, 3.267: 5, 3.769: 1, 1.8: 2, 9.091: 1, 4.455: 1, 10.125: 1, 6.76: 2, 5.556: 1, 9.308: 1, 9.8: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
