"""main.py identifier nsb profile vs RUNBOOK.md (#6082). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def nsb(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    beta = max(0.01, S); a = beta / S
    def psi(x):
        r = 0.0
        while x < 10: r -= 1 / x; x += 1
        return r + math.log(x) - 1 / (2 * x) - 1 / (12 * x * x) + 1 / (120 * x ** 4)
    return round(sum((psi(beta + 1) - psi(v + a + 1)) * (v + a) / (beta + n) for v in vals), 3)
class IdNsb(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(nsb(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.383: 16, 1.563: 4, 0.95: 59, 1.093: 22, 0.968: 10, 0.583: 123, 1.072: 2, 0.692: 43, 0.472: 23, 1.186: 5, 0.0: 211, 1.387: 5, 1.112: 3, 0.873: 28, 1.299: 4, 0.783: 99, 1.026: 12, 1.159: 13, 1.06: 5, 0.333: 105, 1.492: 4, 0.728: 11, 1.52: 3, 1.218: 12, 0.689: 6, 1.338: 9, 0.916: 2, 0.19: 15, 1.088: 1, 1.429: 3, 1.018: 1, 1.276: 3, 0.083: 3, 0.042: 2, 1.329: 2, 0.482: 2, 0.807: 4, 1.001: 1, 0.795: 1, 1.437: 1, 1.666: 6, 1.042: 2, 1.229: 1, 0.28: 5, 0.589: 1, -0.2: 2, 1.2: 1, 0.617: 1, 1.392: 1, 1.117: 1, 0.897: 1, 0.964: 1, 1.381: 1, 1.4: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
