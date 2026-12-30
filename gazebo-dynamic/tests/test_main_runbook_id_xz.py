"""main.py identifier xz profile vs RUNBOOK.md (#7312). Static."""
import ast, lzma, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({85.333: 118, 44.308: 11, 73.143: 57, 60.444: 42, 120.0: 138, 41.143: 11, 102.4: 127, 45.333: 17, 240.0: 91, 64.0: 30, 49.455: 12, 160.0: 107, 38.4: 4, 0.0: 120, 54.4: 10, 30.4: 7, 33.778: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
