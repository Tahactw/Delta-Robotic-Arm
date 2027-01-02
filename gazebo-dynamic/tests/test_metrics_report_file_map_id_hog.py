"""metrics_report.py identifier hog profile vs FILE_MAP.md (#7824). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def hog(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((64 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdHog(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(hog(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({60.364: 34, 65.6: 34, 72.0: 25, 46.4: 12, 56.0: 27, 200.0: 123, 152.0: 130, 36.8: 3, 90.286: 69, 49.143: 22, 123.2: 131, 80.0: 52, 104.0: 191, 41.882: 2, 40.0: 2, 35.429: 5, 31.04: 3, 52.308: 9, 44.0: 6, 296.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
