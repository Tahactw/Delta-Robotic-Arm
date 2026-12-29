"""main.py identifier margalef profile vs RUNBOOK.md (#5482). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def margalef(i):
    return round((len(set(i)) - 1) / math.log(len(i)), 3) if len(i) > 1 else 0.0
class IdMargalef(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(margalef(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.674: 16, 4.289: 4, 2.791: 59, 3.083: 22, 2.731: 10, 2.164: 123, 3.031: 5, 2.232: 43, 1.864: 23, 3.219: 5, 1.443: 106, 3.789: 6, 2.569: 28, 3.509: 4, 2.485: 99, 2.885: 12, 3.186: 13, 2.919: 7, 1.82: 105, 4.062: 4, 2.276: 17, 4.17: 3, 0.0: 120, 3.366: 12, 3.622: 9, 2.606: 3, 3.04: 1, 3.909: 3, 2.817: 2, 3.474: 3, 1.243: 5, 3.641: 2, 1.924: 2, 2.404: 4, 2.415: 1, 3.899: 1, 4.673: 6, 3.336: 1, 1.542: 5, 2.056: 2, 0.91: 2, 3.338: 1, 3.806: 1, 3.119: 1, 2.729: 1, 3.753: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
