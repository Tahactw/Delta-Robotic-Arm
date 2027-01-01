"""main.py identifier zoo profile vs RUNBOOK.md (#7702). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({88.0: 118, 44.923: 11, 76.571: 57, 61.333: 42, 128.0: 138, 42.286: 11, 104.0: 127, 48.0: 17, 248.0: 91, 68.0: 30, 51.636: 12, 168.0: 107, 40.0: 4, 0.0: 120, 56.0: 10, 32.0: 7, 34.667: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
