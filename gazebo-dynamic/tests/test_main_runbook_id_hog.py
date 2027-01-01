"""main.py identifier hog profile vs RUNBOOK.md (#7822). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({104.0: 118, 52.308: 11, 90.286: 57, 72.0: 42, 152.0: 138, 49.143: 11, 123.2: 127, 56.0: 17, 296.0: 91, 80.0: 30, 60.364: 12, 200.0: 107, 46.4: 4, 0.0: 120, 65.6: 10, 36.8: 7, 40.0: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
