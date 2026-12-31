"""main.py identifier tsallis profile vs RUNBOOK.md (#5152). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def tsallis(i):
    c = Counter(i); n = len(i)
    return round(1 - sum((v / n) ** 2 for v in c.values()), 3)
class IdTsallis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(tsallis(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.722: 16, 0.911: 4, 0.833: 59, 0.857: 22, 0.84: 13, 0.75: 123, 0.847: 3, 0.778: 43, 0.72: 23, 0.875: 17, 0.5: 91, 0.888: 9, 0.878: 3, 0.816: 28, 0.8: 99, 0.844: 12, 0.864: 13, 0.86: 5, 0.667: 105, 0.907: 4, 0.79: 11, 0.909: 3, 0.0: 120, 0.741: 6, 0.889: 11, 0.625: 15, 0.9: 3, 0.861: 1, 0.88: 3, 0.64: 3, 0.56: 2, 0.688: 2, 0.812: 4, 0.819: 1, 0.899: 1, 0.92: 6, 0.843: 2, 0.876: 1, 0.694: 5, 0.735: 1, 0.444: 2, 0.89: 1, 0.776: 1, 0.901: 1, 0.852: 2, 0.82: 1, 0.893: 1, 0.898: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
