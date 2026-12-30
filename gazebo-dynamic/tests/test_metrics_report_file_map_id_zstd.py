"""metrics_report.py identifier zstd profile vs FILE_MAP.md (#6984). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({2.805: 7, 3.425: 11, 3.253: 17, 2.727: 2, 3.062: 10, 3.832: 2, 3.202: 2, 3.987: 2, 2.231: 3, 1.632: 113, 2.737: 2, 3.583: 8, 2.062: 118, 3.753: 3, 2.813: 9, 2.178: 5, 3.365: 2, 2.48: 3, 0.916: 10, 3.366: 8, 3.477: 2, 2.917: 25, 2.4: 126, 2.847: 20, 2.601: 39, 2.679: 69, 3.431: 2, 3.618: 2, 1.522: 12, 3.478: 7, 3.393: 12, 3.696: 9, 3.677: 6, 3.218: 11, 3.492: 5, 3.702: 3, 3.125: 23, 3.314: 5, 3.772: 5, 3.028: 4, 2.313: 119, 3.311: 3, 3.956: 6, 3.372: 4, 3.631: 3, 2.569: 2, 2.041: 2, 1.031: 6, 2.952: 3, 0.0: 51, 2.802: 1, 2.474: 5, 1.948: 3, 1.529: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
