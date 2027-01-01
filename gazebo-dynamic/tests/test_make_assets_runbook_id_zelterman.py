"""make_assets.py identifier zelterman profile vs RUNBOOK.md (#5723). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def zelterman(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    f1 = vals.count(1); f2 = vals.count(2)
    if f1 == 0: return float(S)
    lam = 1 - 2 * f2 / f1
    if lam <= 0: return float(S)
    return round(S / (1 - math.exp(-lam)), 3)
class IdZelterman(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(zelterman(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({7.91: 17, 6.328: 44, 3.0: 4, 4.746: 24, 11.074: 2, 1.582: 8, 13.298: 7, 12.656: 8, 12.707: 3, 3.164: 19, 9.492: 1, 2.0: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
