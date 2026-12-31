"""main.py identifier arj profile vs RUNBOOK.md (#7612). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({72.0: 118, 37.538: 11, 62.857: 57, 50.667: 42, 104.0: 138, 35.429: 11, 84.8: 127, 40.0: 17, 200.0: 91, 56.0: 30, 42.909: 12, 136.0: 107, 33.6: 4, 0.0: 120, 46.4: 10, 27.2: 7, 29.333: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
