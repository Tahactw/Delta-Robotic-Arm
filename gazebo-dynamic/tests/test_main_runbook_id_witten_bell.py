"""main.py identifier witten_bell profile vs RUNBOOK.md (#6232). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({2.025: 16, 3.163: 4, 2.485: 59, 2.639: 22, 2.599: 10, 2.079: 123, 2.774: 2, 2.272: 43, 2.043: 23, 2.846: 5, 1.386: 91, 3.032: 5, 2.834: 3, 2.458: 28, 2.955: 4, 2.303: 99, 2.616: 12, 2.752: 13, 2.726: 5, 1.792: 105, 3.142: 4, 2.396: 11, 3.091: 3, 0.0: 120, 2.773: 12, 2.338: 6, 2.965: 9, 2.589: 2, 1.748: 15, 2.707: 1, 2.996: 3, 2.718: 1, 2.871: 3, 1.733: 3, 1.667: 2, 2.89: 2, 2.138: 2, 2.441: 4, 2.692: 1, 2.525: 1, 3.063: 1, 3.342: 6, 2.698: 2, 2.857: 1, 1.972: 5, 2.21: 1, 1.332: 2, 2.987: 1, 2.254: 1, 3.106: 1, 2.791: 1, 2.558: 1, 2.69: 1, 2.979: 1, 3.053: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
