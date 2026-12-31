"""make_assets.py identifier chao2 profile vs RUNBOOK.md (#5783). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def chao2(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    Q1 = vals.count(1); Q2 = vals.count(2)
    return round(S + (Q1 * (Q1 - 1)) / (2 * (Q2 + 1)), 3)
class IdChao2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(chao2(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({15.0: 15, 10.0: 44, 3.5: 4, 6.0: 24, 28.0: 2, 1.0: 8, 11.0: 9, 36.0: 4, 8.0: 3, 3.0: 19, 21.0: 1, 29.0: 4, 2.0: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
