"""metrics_report.py identifier wolpert_wolf profile vs FILE_MAP.md (#6114). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({1.773: 7, 2.098: 18, 1.995: 17, 1.743: 2, 1.881: 33, 2.356: 2, 2.003: 2, 2.427: 2, 1.442: 3, 0.95: 125, 1.754: 2, 2.191: 11, 1.218: 118, 2.367: 3, 1.756: 9, 1.409: 5, 2.116: 2, 1.596: 3, 0.583: 16, 2.109: 8, 2.183: 2, 1.752: 45, 1.429: 245, 1.603: 108, 2.189: 2, 2.284: 2, 2.1: 12, 2.277: 9, 2.28: 6, 1.998: 11, 2.225: 5, 2.37: 3, 2.089: 5, 2.276: 5, 1.884: 4, 2.095: 3, 2.428: 6, 2.104: 4, 1.609: 2, 1.379: 2, 1.865: 3, 0.0: 51, 1.763: 1, 1.585: 5, 1.229: 3, 0.968: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
