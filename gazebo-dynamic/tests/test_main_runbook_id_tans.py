"""main.py identifier tans profile vs RUNBOOK.md (#6682). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def tans(i):
    n = len(i); c = Counter(i)
    if len(c) <= 1: return 0.0
    q = {ch: max(1, round(64 * v / n)) for ch, v in c.items()}
    tot = sum(q.values())
    cl = sum(v * math.log2(tot / q[ch]) for ch, v in c.items()) / n
    spread = len(c) / 64
    return round(cl + spread, 3)
class IdTans(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(tans(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.981: 16, 3.734: 4, 2.679: 59, 2.917: 22, 2.835: 10, 2.062: 123, 3.093: 2, 2.33: 43, 1.984: 23, 3.227: 5, 1.031: 91, 3.498: 5, 3.235: 3, 2.615: 28, 3.395: 4, 2.4: 99, 2.859: 12, 3.073: 13, 3.039: 5, 1.632: 105, 3.697: 4, 2.513: 11, 3.631: 3, 0.0: 120, 3.125: 12, 2.375: 6, 3.409: 9, 2.832: 2, 1.547: 15, 2.972: 1, 3.478: 3, 3.045: 1, 3.263: 3, 1.569: 3, 1.418: 2, 3.311: 2, 2.078: 2, 2.594: 4, 2.982: 1, 2.736: 1, 3.565: 1, 4.02: 6, 2.971: 2, 3.236: 1, 1.905: 5, 2.206: 1, 0.95: 2, 3.495: 1, 2.314: 1, 3.652: 1, 3.11: 1, 2.757: 1, 2.998: 1, 3.434: 1, 3.553: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
