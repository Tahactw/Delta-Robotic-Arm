"""make_assets.py identifier bzip2 profile vs RUNBOOK.md (#7283). Static."""
import ast, bz2, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def bz(i):
    n = len(i)
    if n <= 1: return 0.0
    return round(len(bz2.compress(i.encode(), 9)) * 8 / n, 3)
class IdBzip2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(bz(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({67.2: 15, 84.0: 21, 80.0: 23, 82.0: 4, 106.667: 23, 50.286: 2, 0.0: 8, 49.143: 6, 47.0: 3, 43.0: 2, 45.0: 1, 56.0: 4, 156.0: 19, 36.0: 4, 48.0: 1, 98.667: 1, 101.333: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
