"""metrics_report.py identifier heaps profile vs FILE_MAP.md (#5334). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({0.812: 9, 0.96: 11, 0.954: 17, 0.845: 3, 0.946: 10, 0.947: 2, 0.884: 2, 0.975: 2, 0.732: 3, 1.0: 495, 0.965: 8, 0.856: 3, 0.886: 9, 0.827: 5, 0.85: 2, 0.815: 3, 0.631: 10, 0.873: 11, 0.909: 2, 0.936: 20, 0.921: 39, 0.846: 2, 0.86: 2, 0.792: 12, 0.927: 12, 0.942: 9, 0.918: 6, 0.916: 11, 0.788: 5, 0.797: 3, 0.898: 128, 0.903: 7, 0.952: 6, 0.862: 7, 0.774: 5, 0.0: 51, 0.683: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
