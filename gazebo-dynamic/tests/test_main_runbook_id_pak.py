"""main.py identifier pak profile vs RUNBOOK.md (#7732). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def pak(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((56 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdPak(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(pak(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({93.333: 118, 47.385: 11, 81.143: 57, 64.889: 42, 136.0: 138, 44.571: 11, 110.4: 127, 50.667: 17, 264.0: 91, 72.0: 30, 54.545: 12, 178.667: 107, 42.133: 4, 0.0: 120, 59.2: 10, 33.6: 7, 36.444: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
