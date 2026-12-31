"""main.py identifier lha profile vs RUNBOOK.md (#7642). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def lha(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((22 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdLha(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lha(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({48.0: 118, 26.462: 11, 42.286: 57, 34.667: 42, 68.0: 138, 25.143: 11, 56.0: 127, 28.0: 17, 128.0: 91, 38.0: 30, 29.818: 12, 88.0: 107, 24.0: 4, 0.0: 120, 32.0: 10, 20.0: 7, 21.333: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
