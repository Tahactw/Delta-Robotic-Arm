"""make_assets.py identifier adaptive_huffman profile vs RUNBOOK.md (#6803). Static."""
import ast, heapq, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({6.4: 15, 6.25: 44, 5.25: 4, 6.0: 50, 6.571: 2, 0.0: 8, 6.75: 4, 4.75: 2, 5.833: 3, 6.5: 1, 6.1: 4, 4.667: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
