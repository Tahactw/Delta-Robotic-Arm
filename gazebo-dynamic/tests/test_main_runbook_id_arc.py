"""main.py identifier arc profile vs RUNBOOK.md (#7672). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def arc(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((44 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdArc(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(arc(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({77.333: 118, 40.0: 11, 67.429: 57, 54.222: 42, 112.0: 138, 37.714: 11, 91.2: 127, 42.667: 17, 216.0: 91, 60.0: 30, 45.818: 12, 146.667: 107, 35.733: 4, 0.0: 120, 49.6: 10, 28.8: 7, 31.111: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
