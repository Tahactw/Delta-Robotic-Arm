"""metrics_report.py identifier zelterman profile vs FILE_MAP.md (#5724). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({7.0: 10, 18.499: 11, 17.057: 17, 15.515: 2, 15.672: 10, 27.613: 2, 9.0: 2, 24.521: 2, 5.0: 3, 4.746: 113, 19.976: 8, 6.328: 118, 13.0: 6, 38.617: 9, 7.91: 133, 10.0: 10, 15.249: 3, 2.0: 10, 20.349: 2, 11.074: 25, 14.386: 20, 13.298: 39, 9.492: 74, 31.558: 2, 12.0: 2, 3.0: 17, 15.82: 7, 25.415: 12, 26.596: 9, 42.333: 6, 25.82: 11, 11.0: 5, 12.656: 26, 18.953: 5, 18.984: 5, 28.222: 4, 12.707: 119, 28.689: 3, 28.772: 6, 75.119: 4, 17.402: 3, 6.0: 2, 3.164: 6, 1.582: 51, 4.0: 3}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
