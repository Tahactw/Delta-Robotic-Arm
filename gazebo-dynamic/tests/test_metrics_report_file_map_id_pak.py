"""metrics_report.py identifier pak profile vs FILE_MAP.md (#7734). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def pak(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((56 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdPak(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(pak(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({54.545: 34, 59.2: 34, 64.889: 25, 42.133: 12, 50.667: 27, 178.667: 123, 136.0: 130, 33.6: 3, 81.143: 69, 44.571: 22, 110.4: 131, 72.0: 52, 93.333: 191, 38.118: 2, 36.444: 2, 32.381: 5, 28.48: 3, 47.385: 9, 40.0: 6, 264.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
