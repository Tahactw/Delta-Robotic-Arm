"""main.py identifier huffman profile vs RUNBOOK.md (#6412). Static."""
import ast, heapq, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def huffman(i):
    c = Counter(i); vals = list(c.values()); n = len(i)
    if len(vals) <= 1: return 0.0
    h = [(v, idx) for idx, v in enumerate(vals)]; heapq.heapify(h); cost = 0; nxt = len(h)
    while len(h) > 1:
        a, _ = heapq.heappop(h); b, _ = heapq.heappop(h); cost += a + b
        heapq.heappush(h, (a + b, nxt)); nxt += 1
    H = -sum(v / n * math.log2(v / n) for v in vals)
    return round(cost / n - H, 3)
class IdHuffman(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(huffman(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.082: 240, 0.069: 9, 0.05: 58, 0.052: 31, 0.0: 379, 0.078: 134, 0.032: 5, 0.086: 10, 0.026: 4, 0.025: 11, 0.054: 2, 0.029: 2, 0.061: 1, 0.041: 1, 0.066: 6, 0.064: 2, 0.015: 6, 0.039: 1, 0.031: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
