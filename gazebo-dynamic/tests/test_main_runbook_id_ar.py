"""main.py identifier ar profile vs RUNBOOK.md (#7522). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def ar(i):
    n = len(i)
    if n <= 1: return 0.0
    total = 8 + 60 + len("id.txt/") + n
    total += total % 2
    return round(total * 8 / n, 3)
class IdAr(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(ar(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({109.333: 118, 54.154: 11, 93.714: 57, 74.667: 42, 160.0: 138, 51.429: 11, 128.0: 127, 58.667: 17, 312.0: 91, 84.0: 30, 62.545: 12, 208.0: 107, 48.0: 4, 0.0: 120, 68.8: 10, 38.4: 7, 41.778: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
