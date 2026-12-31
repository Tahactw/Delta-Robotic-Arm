"""make_assets.py identifier tans profile vs RUNBOOK.md (#6683). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def tans(i):
    n = len(i); c = Counter(i)
    if len(c) <= 1: return 0.0
    q = {ch: max(1, round(64 * v / n)) for ch, v in c.items()}
    tot = sum(q.values())
    cl = sum(v * math.log2(tot / q[ch]) for ch, v in c.items()) / n
    spread = len(c) / 64
    return round(cl + spread, 3)
class IdTans(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(tans(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.4: 15, 2.062: 44, 1.547: 4, 1.632: 24, 2.917: 2, 0.0: 8, 2.615: 7, 3.125: 4, 2.078: 2, 2.33: 3, 1.031: 19, 2.679: 1, 2.972: 4, 0.95: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
