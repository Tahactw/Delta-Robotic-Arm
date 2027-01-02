"""main.py identifier rar profile vs RUNBOOK.md (#7552). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({61.333: 118, 32.615: 11, 53.714: 57, 43.556: 42, 88.0: 138, 30.857: 11, 72.0: 127, 34.667: 17, 168.0: 91, 48.0: 30, 37.091: 12, 114.667: 107, 29.333: 4, 0.0: 120, 40.0: 10, 24.0: 7, 25.778: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
