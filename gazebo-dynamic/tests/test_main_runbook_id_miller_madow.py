"""main.py identifier miller_madow profile vs RUNBOOK.md (#5932). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def miller_madow(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    H = -sum((v / n) * math.log(v / n) for v in vals)
    return round(H + (S - 1) / (2 * n), 3)
class IdMillerMadow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(miller_madow(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.58: 16, 2.881: 4, 2.208: 59, 2.374: 22, 2.222: 10, 1.761: 124, 2.331: 2, 1.894: 43, 1.632: 23, 2.472: 5, 0.943: 91, 2.662: 5, 2.43: 3, 2.105: 28, 2.591: 4, 2.009: 99, 2.281: 12, 2.432: 13, 2.338: 5, 1.432: 105, 2.797: 4, 1.955: 11, 2.852: 3, 0.0: 120, 2.517: 12, 1.859: 6, 2.629: 9, 2.187: 2, 1.29: 15, 2.323: 1, 2.753: 3, 2.314: 1, 2.564: 3, 1.255: 3, 1.15: 2, 2.642: 2, 1.636: 2, 2.045: 4, 2.271: 1, 2.07: 1, 2.736: 1, 2.973: 6, 2.29: 2, 2.509: 1, 1.491: 5, 0.803: 2, 2.553: 1, 1.836: 1, 2.705: 1, 2.366: 1, 2.134: 1, 2.261: 1, 2.681: 1, 2.699: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
