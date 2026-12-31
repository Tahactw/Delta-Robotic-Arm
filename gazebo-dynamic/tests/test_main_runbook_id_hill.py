"""main.py identifier hill profile vs RUNBOOK.md (#5122). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def hill(i):
    c = Counter(i); n = len(i)
    return round(math.exp(-sum((v / n) * math.log(v / n) for v in c.values())), 3)
class IdHill(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(hill(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({3.78: 16, 11.685: 4, 6.0: 59, 7.0: 22, 6.614: 10, 4.0: 125, 7.729: 2, 4.762: 43, 3.789: 23, 8.485: 5, 2.0: 91, 10.02: 5, 8.533: 3, 5.742: 28, 9.441: 4, 5.0: 99, 6.727: 12, 7.715: 13, 7.537: 5, 3.0: 105, 11.368: 4, 5.349: 11, 11.0: 3, 1.0: 120, 8.0: 12, 4.86: 6, 9.524: 9, 6.598: 2, 2.828: 15, 7.192: 1, 10.0: 4, 7.56: 1, 8.706: 3, 2.872: 3, 2.586: 2, 9.0: 2, 5.657: 4, 7.237: 1, 6.172: 1, 10.503: 1, 13.777: 6, 7.187: 2, 8.549: 1, 3.586: 5, 4.371: 1, 1.89: 2, 4.711: 1, 11.014: 1, 7.829: 1, 6.261: 1, 7.327: 1, 9.698: 1, 10.402: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
