"""metrics_report.py identifier bzip2 profile vs FILE_MAP.md (#7284). Static."""
import ast, bz2, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def bz(i):
    n = len(i)
    if n <= 1: return 0.0
    return round(len(bz2.compress(i.encode(), 9)) * 8 / n, 3)
class IdBzip2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(bz(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({34.909: 15, 40.8: 7, 37.6: 8, 35.636: 14, 40.0: 19, 28.8: 2, 32.667: 14, 28.267: 2, 38.222: 3, 106.667: 83, 33.333: 10, 80.0: 28, 21.6: 3, 49.143: 26, 25.6: 2, 33.455: 2, 39.111: 3, 98.667: 10, 28.571: 8, 101.333: 30, 30.286: 2, 50.286: 20, 36.8: 9, 67.2: 121, 46.0: 5, 51.429: 6, 56.0: 183, 24.941: 2, 24.0: 2, 84.0: 89, 38.4: 6, 29.143: 12, 27.733: 6, 21.333: 5, 18.24: 3, 45.0: 9, 30.769: 9, 44.0: 15, 47.0: 18, 40.889: 4, 88.0: 13, 27.0: 6, 48.0: 14, 34.0: 3, 36.364: 3, 43.0: 5, 156.0: 6, 64.0: 5, 53.714: 3, 0.0: 51, 58.667: 3, 54.667: 2, 57.333: 3, 65.6: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
