"""make_assets.py identifier lmoment profile vs RUNBOOK.md (#4913). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def lmoment(i):
    c = sorted(Counter(i).values())
    n = len(c)
    if n == 1:
        return 0.0
    b0 = sum(c) / n
    b1 = sum(v * (idx / (n - 1)) for idx, v in enumerate(c)) / n
    l2 = 2 * b1 - b0
    return round(l2 / b0, 3) if b0 else 0.0
class IdLmoment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lmoment(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.0: 117, 0.25: 4, 0.143: 7, 0.375: 2, 0.167: 3, 0.2: 4, 0.333: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
