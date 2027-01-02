"""main.py identifier grp profile vs RUNBOOK.md (#7792). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({98.667: 118, 49.846: 11, 85.714: 57, 68.444: 42, 144.0: 138, 46.857: 11, 116.8: 127, 53.333: 17, 280.0: 91, 76.0: 30, 57.455: 12, 189.333: 107, 44.267: 4, 0.0: 120, 62.4: 10, 35.2: 7, 38.222: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
