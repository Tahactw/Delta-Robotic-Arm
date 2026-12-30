"""main.py identifier lmoment profile vs RUNBOOK.md (#4912). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def lmoment(i):
    c = sorted(Counter(i).values())
    n = len(c)
    if n == 1:
        return 0.0
    b0 = sum(c) / n
    b1 = sum(v * (idx / (n - 1)) for idx, v in enumerate(c)) / n
    l2 = 2 * b1 - b0
    return round(l2 / b0, 3) if b0 else 0.0
class IdLmoment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lmoment(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.222: 16, 0.077: 4, 0.0: 639, 0.185: 10, 0.304: 2, 0.167: 43, 0.2: 38, 0.188: 5, 0.179: 7, 0.143: 28, 0.125: 12, 0.111: 13, 0.195: 5, 0.164: 4, 0.289: 11, 0.333: 13, 0.148: 9, 0.25: 15, 0.19: 1, 0.1: 3, 0.4: 2, 0.375: 2, 0.262: 1, 0.306: 1, 0.138: 1, 0.207: 6, 0.247: 2, 0.159: 1, 0.286: 1, 0.24: 1, 0.214: 1, 0.232: 1, 0.269: 1, 0.267: 1, 0.253: 1, 0.091: 1, 0.171: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
