"""metrics_report.py identifier arj profile vs FILE_MAP.md (#7614). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def arj(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((40 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdArj(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(arj(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({42.909: 34, 46.4: 34, 50.667: 25, 33.6: 12, 40.0: 27, 136.0: 123, 104.0: 130, 27.2: 3, 62.857: 69, 35.429: 22, 84.8: 131, 56.0: 52, 72.0: 191, 30.588: 2, 29.333: 2, 26.286: 5, 23.36: 3, 37.538: 9, 32.0: 6, 200.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
