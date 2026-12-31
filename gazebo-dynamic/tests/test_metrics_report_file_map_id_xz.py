"""metrics_report.py identifier xz profile vs FILE_MAP.md (#7314). Static."""
import ast, lzma, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def xz(i):
    n = len(i)
    if n <= 1: return 0.0
    return round(len(lzma.compress(i.encode(), format=lzma.FORMAT_XZ, preset=6)) * 8 / n, 3)
class IdXz(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(xz(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({49.455: 34, 54.4: 34, 60.444: 25, 38.4: 12, 45.333: 27, 160.0: 123, 120.0: 130, 30.4: 3, 73.143: 69, 41.143: 22, 102.4: 131, 64.0: 52, 85.333: 191, 35.765: 2, 33.778: 2, 30.476: 5, 26.88: 3, 44.308: 9, 36.0: 6, 240.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
