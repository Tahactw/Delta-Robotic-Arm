"""make_assets.py identifier miller_madow profile vs RUNBOOK.md (#5933). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def miller_madow(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    H = -sum((v / n) * math.log(v / n) for v in vals)
    return round(H + (S - 1) / (2 * n), 3)
class IdMillerMadow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(miller_madow(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.009: 15, 1.761: 44, 1.29: 4, 1.432: 24, 2.374: 2, 0.0: 8, 2.105: 7, 2.517: 4, 1.636: 2, 1.894: 3, 0.943: 19, 2.208: 1, 2.323: 4, 0.803: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
