"""main.py identifier wolpert_wolf profile vs RUNBOOK.md (#6112). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def wolpert_wolf(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    a = 1.0
    def psi(x):
        r = 0.0
        while x < 10: r -= 1 / x; x += 1
        return r + math.log(x) - 1 / (2 * x) - 1 / (12 * x * x) + 1 / (120 * x ** 4)
    return round(sum((psi(S * a + n + 1) - psi(v + a + 1)) * (v + a) / (S * a + n) for v in vals), 3)
class IdWolpertWolf(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(wolpert_wolf(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.229: 16, 2.276: 4, 1.603: 87, 1.752: 34, 1.756: 10, 1.218: 146, 1.977: 2, 1.429: 142, 2.003: 5, 0.583: 93, 2.183: 5, 2.017: 3, 2.104: 4, 1.881: 26, 1.89: 5, 0.95: 120, 2.28: 4, 1.596: 11, 2.191: 3, 0.0: 120, 1.557: 6, 2.1: 9, 1.763: 2, 1.865: 1, 2.098: 4, 1.898: 1, 1.995: 5, 0.968: 3, 0.926: 2, 1.379: 2, 1.609: 4, 1.749: 1, 2.193: 1, 2.494: 6, 1.872: 2, 1.998: 1, 1.217: 5, 1.409: 1, 2.207: 1, 1.437: 1, 2.284: 1, 1.979: 1, 1.743: 1, 1.891: 1, 2.196: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
