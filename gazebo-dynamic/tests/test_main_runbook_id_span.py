"""main.py identifier span profile vs RUNBOOK.md (#5242). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def span(i):
    return max(map(ord, i)) - min(map(ord, i))
class IdSpan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(span(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({17: 44, 23: 40, 14: 21, 20: 48, 21: 59, 15: 66, 18: 103, 26: 13, 19: 66, 24: 11, 16: 51, 30: 10, 1: 6, 11: 26, 22: 40, 4: 33, 10: 4, 13: 12, 0: 120, 25: 13, 52: 2, 31: 2, 40: 1, 33: 1, 36: 10, 12: 10, 35: 2, 65: 2, 39: 4, 49: 2, 51: 4, 64: 2, 63: 4, 68: 28, 2: 21, 7: 1, 6: 3, 5: 4, 27: 3, 8: 3, 9: 6, 61: 1, 45: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
