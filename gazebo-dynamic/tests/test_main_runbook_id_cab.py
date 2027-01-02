"""main.py identifier cab profile vs RUNBOOK.md (#7582). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def cab(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((36 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdCab(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(cab(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({66.667: 118, 35.077: 11, 58.286: 57, 47.111: 42, 96.0: 138, 33.143: 11, 78.4: 127, 37.333: 17, 184.0: 91, 52.0: 30, 40.0: 12, 125.333: 107, 31.467: 4, 0.0: 120, 43.2: 10, 25.6: 7, 27.556: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
