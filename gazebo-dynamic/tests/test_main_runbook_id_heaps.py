"""main.py identifier heaps profile vs RUNBOOK.md (#5332). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def heaps(i):
    return round(math.log(len(set(i))) / math.log(len(i)), 3) if len(i) > 1 else 0.0
class IdHeaps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(heaps(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.774: 18, 0.969: 4, 1.0: 519, 0.886: 10, 0.833: 5, 0.898: 47, 0.861: 23, 0.884: 5, 0.909: 6, 0.921: 28, 0.936: 12, 0.946: 13, 0.867: 7, 0.918: 4, 0.815: 17, 0.0: 120, 0.927: 9, 0.845: 3, 0.792: 15, 0.903: 1, 0.837: 2, 0.954: 3, 0.683: 5, 0.862: 4, 0.783: 1, 0.935: 1, 0.904: 6, 0.916: 1, 0.712: 5, 0.827: 2, 0.631: 2, 0.8: 1, 0.86: 1, 0.857: 1, 0.811: 1, 0.96: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
