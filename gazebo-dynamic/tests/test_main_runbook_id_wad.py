"""main.py identifier wad profile vs RUNBOOK.md (#7762). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def wad(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((28 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdWad(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(wad(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({56.0: 118, 30.154: 11, 49.143: 57, 40.0: 42, 80.0: 138, 28.571: 11, 65.6: 127, 32.0: 17, 152.0: 91, 44.0: 30, 34.182: 12, 104.0: 107, 27.2: 4, 0.0: 120, 36.8: 10, 22.4: 7, 24.0: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
