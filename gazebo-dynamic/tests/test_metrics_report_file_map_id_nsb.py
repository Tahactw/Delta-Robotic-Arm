"""metrics_report.py identifier nsb profile vs FILE_MAP.md (#6084). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({0.871: 7, 1.381: 11, 1.276: 17, 0.897: 2, 1.159: 10, 1.609: 2, 1.186: 2, 1.717: 2, 0.474: 3, 0.333: 113, 0.852: 2, 1.476: 8, 0.583: 118, 1.458: 3, 0.968: 9, 0.589: 5, 1.229: 13, 0.728: 3, -0.2: 10, 1.262: 8, 1.387: 2, 1.093: 25, 0.783: 131, 1.026: 20, 0.873: 39, 0.95: 69, 1.282: 2, 1.392: 2, 0.19: 12, 1.429: 7, 1.338: 12, 1.526: 9, 1.492: 6, 1.187: 5, 1.323: 3, 1.218: 23, 1.284: 5, 1.603: 5, 1.107: 4, 0.692: 119, 1.248: 3, 1.685: 6, 1.299: 4, 1.52: 3, 0.807: 2, 0.482: 2, 0.0: 57, 1.088: 3, 0.916: 1, 0.383: 3, 0.083: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
