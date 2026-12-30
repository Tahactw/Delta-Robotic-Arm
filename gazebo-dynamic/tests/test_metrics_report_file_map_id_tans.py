"""metrics_report.py identifier tans profile vs FILE_MAP.md (#6684). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({2.842: 7, 3.434: 11, 3.263: 17, 2.757: 2, 3.073: 10, 3.845: 2, 3.227: 2, 3.993: 2, 2.275: 3, 1.632: 113, 2.773: 2, 3.591: 8, 2.062: 118, 3.788: 3, 2.835: 9, 2.206: 5, 3.399: 2, 2.513: 3, 0.95: 10, 3.394: 8, 3.498: 2, 2.917: 25, 2.4: 126, 2.859: 20, 2.615: 39, 2.679: 69, 3.466: 2, 3.652: 2, 1.547: 12, 3.478: 7, 3.409: 12, 3.711: 9, 3.697: 6, 3.236: 11, 3.54: 5, 3.75: 3, 3.125: 23, 3.337: 5, 3.772: 5, 3.048: 4, 2.33: 119, 3.34: 3, 3.969: 6, 3.395: 4, 3.631: 3, 2.594: 2, 2.078: 2, 1.031: 6, 2.972: 3, 0.0: 51, 2.832: 1, 2.499: 5, 1.981: 3, 1.569: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
