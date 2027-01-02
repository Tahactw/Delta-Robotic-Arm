"""main.py identifier hqx profile vs RUNBOOK.md (#7852). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def hqx(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((68 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdHqx(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(hqx(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({109.333: 118, 54.769: 11, 94.857: 57, 75.556: 42, 160.0: 138, 51.429: 11, 129.6: 127, 58.667: 17, 312.0: 91, 84.0: 30, 63.273: 12, 210.667: 107, 48.533: 4, 0.0: 120, 68.8: 10, 38.4: 7, 41.778: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
