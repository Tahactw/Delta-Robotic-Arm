"""metrics_report.py identifier huffman profile vs FILE_MAP.md (#6414). Static."""
import ast, heapq, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({0.086: 32, 0.078: 160, 0.054: 5, 0.052: 19, 0.026: 12, 0.082: 341, 0.025: 6, 0.064: 2, 0.0: 240, 0.066: 3, 0.015: 5, 0.05: 86, 0.032: 5, 0.06: 2, 0.039: 2, 0.061: 5, 0.057: 3, 0.069: 4, 0.094: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
