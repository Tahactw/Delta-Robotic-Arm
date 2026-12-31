"""make_assets.py identifier rarefaction profile vs RUNBOOK.md (#5093). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def rarefaction(i):
    c = Counter(i); n = len(i); m = n // 2
    if m == 0: return float(len(c))
    tot = 0.0
    for v in c.values():
        if n - v < m: tot += 1.0
        else: tot += 1 - math.comb(n - v, m) / math.comb(n, m)
    return round(tot, 3)
class IdRarefaction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(rarefaction(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.0: 59, 1.833: 4, 1.0: 52, 3.0: 3, 2.857: 7, 4.0: 4, 2.986: 2, 2.8: 3, 4.417: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
