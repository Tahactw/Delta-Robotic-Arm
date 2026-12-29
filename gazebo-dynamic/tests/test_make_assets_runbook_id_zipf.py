"""make_assets.py identifier zipf rank-frequency distribution vs RUNBOOK.md (#4523). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
class IdZipf(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        freq = sorted(Counter(ids).values(), reverse=True)
        cls.counts = Counter((r + 1) * v for r, v in enumerate(freq))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({15: 1, 30: 2, 21: 1, 28: 2, 35: 2, 42: 3, 49: 1, 48: 4, 45: 2, 40: 3, 44: 2, 52: 1, 56: 1, 51: 1, 36: 2, 38: 2, 46: 1, 50: 1, 26: 1, 27: 1, 29: 1, 31: 1, 32: 1, 33: 1, 34: 1, 37: 1, 39: 1, 41: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(k * v for k, v in self.counts.items()), 1619)
if __name__ == "__main__":
    unittest.main()
