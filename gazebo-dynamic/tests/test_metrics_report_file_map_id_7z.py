"""metrics_report.py identifier 7z profile vs FILE_MAP.md (#7434). Static."""
import ast, lzma, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def sevenz(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((32 + len(lzma.compress(i.encode(), format=lzma.FORMAT_ALONE, preset=6))) * 8 / n, 3)
class Id7z(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(sevenz(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({48.727: 32, 52.8: 18, 52.0: 16, 56.889: 25, 37.867: 10, 45.333: 24, 154.667: 123, 118.0: 130, 30.0: 3, 70.857: 63, 37.333: 2, 48.0: 2, 40.0: 18, 96.0: 131, 64.0: 8, 72.0: 6, 81.333: 191, 33.882: 2, 32.444: 2, 28.952: 5, 25.6: 3, 39.429: 4, 63.0: 44, 41.846: 5, 35.5: 3, 42.462: 4, 228.0: 6, 36.0: 3, 0.0: 51, 44.667: 3}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
