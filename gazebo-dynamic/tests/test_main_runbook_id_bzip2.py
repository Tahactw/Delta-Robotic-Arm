"""main.py identifier bzip2 profile vs RUNBOOK.md (#7282). Static."""
import ast, bz2, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({57.333: 12, 31.385: 3, 56.0: 91, 52.571: 2, 41.778: 5, 84.0: 100, 58.667: 14, 49.143: 20, 28.571: 5, 67.2: 82, 32.667: 15, 156.0: 75, 88.0: 6, 29.143: 4, 50.286: 21, 30.154: 4, 148.0: 16, 80.0: 27, 70.4: 35, 46.0: 16, 35.636: 4, 101.333: 15, 26.667: 3, 40.889: 20, 106.667: 68, 36.364: 3, 39.111: 11, 0.0: 120, 30.286: 1, 37.6: 2, 39.2: 3, 51.429: 13, 45.0: 6, 40.0: 1, 49.0: 2, 44.444: 4, 33.333: 1, 27.733: 1, 82.0: 4, 65.6: 5, 64.0: 4, 42.667: 2, 43.0: 3, 38.4: 2, 32.0: 1, 30.769: 4, 21.6: 6, 34.909: 4, 98.667: 2, 22.8: 1, 48.0: 1, 112.0: 22, 34.182: 1, 44.0: 3, 36.0: 2, 23.556: 1, 68.8: 1, 76.0: 1, 53.333: 1, 29.714: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
