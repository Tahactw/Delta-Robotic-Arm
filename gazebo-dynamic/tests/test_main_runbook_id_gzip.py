"""main.py identifier gzip profile vs RUNBOOK.md (#7342). Static."""
import ast, gzip, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({34.667: 118, 20.308: 11, 30.857: 57, 25.778: 42, 48.0: 138, 19.429: 11, 40.0: 127, 21.333: 17, 88.0: 91, 28.0: 30, 22.545: 12, 61.333: 107, 18.667: 4, 0.0: 120, 24.0: 10, 16.0: 7, 16.889: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
