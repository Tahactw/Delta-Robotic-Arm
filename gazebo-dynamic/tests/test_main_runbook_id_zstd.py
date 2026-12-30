"""main.py identifier zstd profile vs RUNBOOK.md (#6982). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def zstd(i):
    n = len(i); c = Counter(i)
    if len(c) <= 1: return 0.0
    q = {ch: max(1, round(64 * v / n)) for ch, v in c.items()}
    tot = sum(q.values())
    lit = sum(v * math.log2(tot / q[ch]) for ch, v in c.items()) / n
    repeats = n - len(c)
    return round(lit - 0.1 * repeats / n + len(c) / 64, 3)
class IdZstd(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(zstd(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.948: 16, 3.726: 4, 2.679: 59, 2.917: 22, 2.813: 10, 2.062: 123, 3.057: 2, 2.313: 43, 1.964: 23, 3.202: 5, 1.031: 91, 3.477: 5, 3.2: 3, 2.601: 28, 3.372: 4, 2.4: 99, 2.847: 12, 3.062: 13, 3.012: 5, 1.632: 105, 3.677: 4, 2.48: 11, 3.631: 3, 0.0: 120, 3.125: 12, 2.341: 6, 3.393: 9, 2.802: 2, 1.522: 15, 2.952: 1, 3.478: 3, 3.011: 1, 3.253: 3, 1.529: 3, 1.378: 2, 3.311: 2, 2.041: 2, 2.569: 4, 2.948: 1, 2.694: 1, 3.549: 1, 3.995: 6, 2.944: 2, 3.218: 1, 1.862: 5, 2.178: 1, 0.916: 2, 3.45: 1, 2.285: 1, 3.618: 1, 3.079: 1, 2.727: 1, 2.96: 1, 3.425: 1, 3.531: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
