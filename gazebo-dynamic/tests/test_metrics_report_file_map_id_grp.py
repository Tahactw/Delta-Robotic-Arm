"""metrics_report.py identifier grp profile vs FILE_MAP.md (#7794). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def grp(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((60 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdGrp(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(grp(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({57.455: 34, 62.4: 34, 68.444: 25, 44.267: 12, 53.333: 27, 189.333: 123, 144.0: 130, 35.2: 3, 85.714: 69, 46.857: 22, 116.8: 131, 76.0: 52, 98.667: 191, 40.0: 2, 38.222: 2, 33.905: 5, 29.76: 3, 49.846: 9, 42.0: 6, 280.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
