"""main.py identifier 7z profile vs RUNBOOK.md (#7432). Static."""
import ast, lzma, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({81.333: 118, 42.462: 11, 72.0: 13, 57.778: 17, 118.0: 138, 70.857: 44, 39.429: 6, 96.0: 127, 45.333: 8, 228.0: 91, 40.0: 5, 64.0: 19, 48.727: 10, 154.667: 107, 37.333: 4, 56.889: 25, 0.0: 120, 44.667: 9, 52.0: 5, 52.8: 5, 63.0: 11, 30.0: 7, 48.0: 2, 32.889: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
