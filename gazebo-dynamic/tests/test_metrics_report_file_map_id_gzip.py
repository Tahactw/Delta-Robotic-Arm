"""metrics_report.py identifier gzip profile vs FILE_MAP.md (#7344). Static."""
import ast, gzip, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def gz(i):
    n = len(i)
    if n <= 1: return 0.0
    return round(len(gzip.compress(i.encode(), 9, mtime=0)) * 8 / n, 3)
class IdGzip(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(gz(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({22.545: 34, 24.0: 34, 25.778: 25, 18.667: 12, 21.333: 27, 61.333: 123, 48.0: 130, 16.0: 3, 30.857: 69, 19.429: 22, 40.0: 131, 28.0: 52, 34.667: 191, 17.412: 2, 16.889: 2, 15.619: 5, 14.4: 3, 20.308: 9, 18.0: 6, 88.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
