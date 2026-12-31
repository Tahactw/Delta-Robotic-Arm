"""main.py identifier chao2 profile vs RUNBOOK.md (#5782). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def chao2(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    Q1 = vals.count(1); Q2 = vals.count(2)
    return round(S + (Q1 * (Q1 - 1)) / (2 * (Q2 + 1)), 3)
class IdChao2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(chao2(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({4.333: 16, 39.5: 4, 21.0: 63, 28.0: 23, 10.333: 10, 10.0: 127, 14.0: 2, 8.0: 47, 5.5: 23, 12.75: 5, 3.0: 94, 29.0: 6, 11.0: 31, 15.25: 4, 15.0: 99, 14.5: 12, 18.5: 13, 10.5: 5, 6.0: 106, 9.0: 11, 66.0: 3, 1.0: 120, 36.0: 12, 16.0: 7, 19.333: 9, 8.5: 2, 3.5: 15, 55.0: 3, 9.2: 1, 23.0: 4, 4.0: 2, 45.0: 2, 11.333: 1, 28.75: 6, 15.5: 2, 4.5: 5, 2.0: 2, 11.857: 1, 16.2: 1, 30.0: 1, 12.0: 1, 9.5: 1, 18.0: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
