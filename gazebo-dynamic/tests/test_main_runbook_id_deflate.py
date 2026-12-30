"""main.py identifier deflate profile vs RUNBOOK.md (#6922). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def deflate(i):
    n = len(i)
    if n <= 1: return 0.0
    return round(len(zlib.compress(i.encode(), 9)) * 8 / n, 3)
class IdDeflate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(deflate(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({18.667: 118, 12.923: 11, 17.143: 57, 15.111: 42, 24.0: 138, 12.571: 11, 20.8: 127, 13.333: 17, 40.0: 91, 16.0: 30, 13.818: 12, 29.333: 107, 12.267: 4, 0.0: 120, 14.4: 10, 11.2: 7, 11.556: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
