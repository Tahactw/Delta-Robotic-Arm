"""metrics_report.py identifier simpson profile vs FILE_MAP.md (#5544). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({6.368: 7, 9.308: 11, 8.333: 17, 5.556: 2, 7.364: 10, 11.842: 2, 8.0: 25, 13.235: 2, 4.263: 3, 3.0: 113, 5.762: 2, 10.286: 8, 4.0: 118, 11.111: 3, 6.231: 9, 3.769: 5, 9.0: 14, 4.765: 3, 1.8: 10, 8.909: 10, 7.0: 25, 5.0: 126, 6.4: 20, 5.444: 39, 6.0: 69, 8.758: 2, 10.125: 2, 2.667: 12, 10.0: 7, 10.889: 9, 10.714: 6, 8.067: 11, 9.8: 5, 10.593: 3, 8.048: 5, 12.0: 5, 7.143: 4, 4.5: 119, 8.167: 3, 12.8: 6, 8.895: 4, 11.0: 3, 5.333: 2, 3.2: 2, 2.0: 6, 6.25: 4, 1.0: 51, 4.571: 5, 3.6: 3, 2.778: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
