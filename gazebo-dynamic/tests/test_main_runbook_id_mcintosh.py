"""main.py identifier mcintosh profile vs RUNBOOK.md (#5602). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def mcintosh(i):
    c = Counter(i); n = len(i); S = len(c)
    if n <= 1: return 0.0
    return round((n - math.sqrt(sum(v * v for v in c.values()))) / (n - n / math.sqrt(S)), 3)
class IdMcintosh(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(mcintosh(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.946: 19, 0.987: 4, 1.0: 519, 0.964: 11, 0.913: 2, 0.956: 43, 0.942: 24, 0.97: 6, 0.952: 7, 0.975: 12, 0.966: 28, 0.972: 17, 0.977: 13, 0.967: 11, 0.976: 4, 0.916: 11, 0.0: 120, 0.829: 6, 0.965: 2, 0.917: 15, 0.928: 1, 0.98: 3, 0.797: 2, 0.798: 2, 0.958: 4, 0.925: 1, 0.978: 1, 0.934: 2, 0.893: 5, 0.877: 1, 0.869: 2, 0.957: 1, 0.923: 1, 0.926: 1, 0.983: 1, 0.974: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
