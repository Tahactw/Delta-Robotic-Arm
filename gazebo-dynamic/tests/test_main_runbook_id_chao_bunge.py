"""main.py identifier chao_bunge profile vs RUNBOOK.md (#5752). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def chao_bunge(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    num = sum(k * k * vals.count(k) for k in range(1, 11))
    den = sum(k * (k - 1) * vals.count(k) for k in range(1, 11))
    if den == 0: return float(S)
    return round(S + vals.count(1) ** 2 * num / den, 3)
class IdChaoBunge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(chao_bunge(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({14.0: 16, 919.5: 4, 6.0: 59, 7.0: 22, 88.25: 10, 4.0: 123, 76.5: 2, 69.0: 43, 35.5: 23, 117.0: 5, 2.0: 91, 233.75: 5, 47.4: 3, 118.5: 28, 165.167: 4, 5.0: 99, 187.0: 12, 277.5: 13, 78.833: 5, 3.0: 105, 295.5: 4, 40.0: 11, 11.0: 3, 1.0: 120, 8.0: 12, 49.75: 6, 266.0: 9, 49.667: 2, 15.0: 15, 138.667: 1, 10.0: 3, 48.0: 1, 393.0: 3, 5.25: 3, 10.333: 2, 9.0: 2, 31.667: 2, 54.0: 4, 63.0: 1, 36.714: 1, 355.25: 1, 337.667: 6, 93.5: 2, 192.75: 1, 11.5: 5, 39.667: 1, 4.5: 2, 40.333: 1, 29.75: 1, 124.0: 1, 111.083: 1, 63.25: 1, 41.333: 1, 536.5: 1, 224.333: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
