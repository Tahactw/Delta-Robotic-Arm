"""metrics_report.py identifier rar profile vs FILE_MAP.md (#7554). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def rar(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((32 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdRar(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(rar(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({37.091: 34, 40.0: 34, 43.556: 25, 29.333: 12, 34.667: 27, 114.667: 123, 88.0: 130, 24.0: 3, 53.714: 69, 30.857: 22, 72.0: 131, 48.0: 52, 61.333: 191, 26.824: 2, 25.778: 2, 23.238: 5, 20.8: 3, 32.615: 9, 28.0: 6, 168.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
