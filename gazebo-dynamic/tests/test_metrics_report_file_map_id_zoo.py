"""metrics_report.py identifier zoo profile vs FILE_MAP.md (#7704). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def zoo(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((52 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdZoo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(zoo(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({51.636: 34, 56.0: 34, 61.333: 25, 40.0: 12, 48.0: 27, 168.0: 123, 128.0: 130, 32.0: 3, 76.571: 69, 42.286: 22, 104.0: 131, 68.0: 52, 88.0: 191, 36.235: 2, 34.667: 2, 30.857: 5, 27.2: 3, 44.923: 9, 38.0: 6, 248.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
