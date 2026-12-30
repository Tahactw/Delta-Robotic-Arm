"""metrics_report.py identifier witten_bell profile vs FILE_MAP.md (#6234). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def witten_bell(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    ps = [v / (n + S) for v in vals] + [S / (n + S) / S] * S
    return round(-sum(p * math.log(p) for p in ps if p > 0), 3)
class IdWittenBell(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(witten_bell(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.582: 7, 2.979: 11, 2.871: 17, 2.558: 2, 2.752: 10, 3.233: 2, 2.846: 2, 3.319: 2, 2.206: 3, 1.792: 113, 2.553: 2, 3.075: 8, 2.079: 118, 3.187: 3, 2.599: 9, 2.21: 5, 2.942: 2, 2.396: 3, 1.332: 10, 2.947: 8, 3.032: 2, 2.639: 25, 2.303: 126, 2.616: 20, 2.458: 39, 2.485: 69, 2.998: 2, 3.106: 2, 1.748: 12, 2.996: 7, 2.965: 12, 3.151: 9, 3.142: 6, 2.857: 11, 3.0: 5, 3.136: 3, 2.773: 23, 2.932: 5, 3.178: 5, 2.736: 4, 2.272: 119, 2.925: 3, 3.309: 6, 2.955: 4, 3.091: 3, 2.441: 2, 2.138: 2, 1.386: 6, 2.707: 3, 0.0: 51, 2.589: 1, 2.404: 5, 2.025: 3, 1.733: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
