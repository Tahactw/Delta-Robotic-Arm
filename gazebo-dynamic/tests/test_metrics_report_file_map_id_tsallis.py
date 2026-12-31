"""metrics_report.py identifier tsallis profile vs FILE_MAP.md (#5154). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({0.843: 7, 0.893: 11, 0.88: 17, 0.82: 2, 0.864: 10, 0.916: 2, 0.875: 25, 0.924: 2, 0.765: 3, 0.667: 113, 0.826: 2, 0.903: 8, 0.75: 118, 0.91: 3, 0.84: 13, 0.735: 5, 0.889: 14, 0.79: 3, 0.444: 10, 0.888: 14, 0.857: 25, 0.8: 126, 0.844: 20, 0.816: 39, 0.833: 69, 0.886: 2, 0.901: 2, 0.625: 12, 0.9: 7, 0.908: 9, 0.907: 6, 0.876: 16, 0.898: 5, 0.906: 3, 0.917: 5, 0.86: 4, 0.778: 119, 0.878: 3, 0.922: 6, 0.909: 3, 0.812: 2, 0.688: 2, 0.5: 6, 0.0: 51, 0.781: 5, 0.722: 3, 0.64: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
