"""main.py identifier brunet profile vs RUNBOOK.md (#5422). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def brunet(i):
    return round(len(i) ** (len(set(i)) ** -0.172), 3)
class IdBrunet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(brunet(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({4.103: 16, 5.327: 4, 3.731: 59, 4.025: 22, 4.817: 10, 2.981: 123, 6.101: 5, 3.89: 43, 3.554: 23, 5.49: 5, 1.85: 91, 5.738: 6, 4.178: 28, 5.619: 4, 3.388: 99, 4.428: 12, 4.648: 13, 5.349: 7, 2.483: 105, 5.849: 4, 5.025: 17, 4.891: 3, 1.0: 120, 4.281: 12, 5.324: 9, 5.195: 3, 3.151: 15, 5.004: 1, 4.71: 3, 5.684: 2, 4.845: 3, 3.79: 5, 4.507: 2, 4.839: 2, 4.609: 4, 5.919: 1, 5.463: 1, 6.555: 6, 5.172: 1, 4.632: 5, 4.373: 2, 2.652: 2, 7.267: 1, 6.587: 1, 5.799: 1, 6.012: 1, 5.021: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
