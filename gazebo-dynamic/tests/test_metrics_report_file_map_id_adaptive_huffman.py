"""metrics_report.py identifier adaptive_huffman profile vs FILE_MAP.md (#6804). Static."""
import ast, heapq, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({5.455: 7, 6.636: 3, 6.6: 9, 5.5: 7, 6.727: 8, 6.333: 6, 6.8: 2, 6.167: 2, 7.067: 2, 4.778: 3, 6.0: 160, 5.364: 2, 6.75: 31, 6.25: 137, 6.15: 3, 5.778: 3, 5.286: 2, 5.111: 3, 4.667: 10, 6.071: 7, 6.357: 2, 6.571: 25, 6.5: 77, 6.4: 129, 5.941: 2, 6.111: 2, 5.25: 9, 7.0: 7, 6.417: 12, 6.714: 9, 6.467: 3, 6.182: 10, 5.571: 5, 5.72: 3, 6.143: 4, 6.231: 9, 7.167: 5, 5.0: 3, 6.2: 2, 5.833: 114, 6.938: 6, 7.091: 3, 5.667: 5, 5.857: 11, 5.75: 2, 4.75: 2, 5.143: 3, 6.444: 4, 0.0: 51, 5.6: 1, 5.167: 3, 4.4: 5, 6.125: 1, 6.364: 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
