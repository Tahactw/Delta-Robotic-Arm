"""main.py identifier adaptive_huffman profile vs RUNBOOK.md (#6802). Static."""
import ast, heapq, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def _lengths(weights):
    if len(weights) == 1: return {next(iter(weights)): 1}
    heap = []; serial = 0
    for sym, w in weights.items():
        heapq.heappush(heap, (w, serial, [sym])); serial += 1
    lengths = Counter()
    while len(heap) > 1:
        w1, _, s1 = heapq.heappop(heap); w2, _, s2 = heapq.heappop(heap)
        for s in s1 + s2: lengths[s] += 1
        heapq.heappush(heap, (w1 + w2, serial, s1 + s2)); serial += 1
    return lengths
def adaptive_huffman(i):
    n = len(i)
    if n <= 1: return 0.0
    seen = Counter(); bits = 0
    for ch in i:
        weights = dict(seen); weights["\0NYT"] = 1
        lengths = _lengths(weights)
        bits += lengths[ch] if ch in seen else lengths["\0NYT"] + 5
        seen[ch] += 1
    return round(bits / n, 3)
class IdAdaptiveHuffman(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(adaptive_huffman(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({5.0: 18, 6.846: 3, 6.5: 60, 6.571: 22, 5.778: 6, 6.25: 128, 5.571: 2, 5.833: 32, 5.4: 22, 6.083: 5, 6.0: 227, 6.286: 4, 5.786: 3, 6.077: 4, 6.4: 99, 6.125: 7, 6.444: 5, 5.818: 5, 5.167: 5, 6.467: 4, 5.222: 11, 7.091: 3, 0.0: 120, 6.75: 12, 5.667: 12, 5.111: 6, 6.357: 2, 6.417: 8, 5.6: 3, 5.25: 9, 7.0: 3, 6.333: 8, 6.6: 9, 4.6: 5, 6.889: 2, 4.75: 2, 5.75: 4, 5.583: 1, 6.538: 1, 6.273: 1, 6.923: 1, 4.714: 5, 5.143: 1, 4.667: 2, 5.65: 1, 5.727: 1, 5.857: 2, 5.909: 1, 5.286: 1, 5.7: 1, 5.944: 1, 5.692: 1, 5.385: 1, 6.636: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
