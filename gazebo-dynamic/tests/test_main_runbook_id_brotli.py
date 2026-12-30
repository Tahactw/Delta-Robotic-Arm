"""main.py identifier brotli profile vs RUNBOOK.md (#6952). Static."""
import ast, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def brotli(i):
    n = len(i)
    if n <= 1: return 0.0
    ctx = defaultdict(Counter); bits = 0.0; j = 0
    while j < n:
        best = 0
        for start in range(j):
            k = 0
            while j + k < n and i[start + k] == i[j + k] and start + k < j + k: k += 1
            if k > best: best = k
        if best >= 4:
            bits += 6 + math.log2(best)
            for ch in i[j:j + best]:
                prev = i[j - 1] if j else ""
                ctx[prev][ch] += 1; j += 1
        else:
            ch = i[j]; prev = i[j - 1] if j else ""
            cnt = ctx[prev]
            p = (cnt[ch] + 0.5) / (sum(cnt.values()) + 0.5 * 27)
            bits += -math.log2(p); cnt[ch] += 1; j += 1
    return round(bits / n, 3)
class IdBrotli(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(brotli(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({4.772: 46, 4.763: 4, 4.755: 591, 4.59: 2, 4.812: 2, 4.671: 4, 4.784: 3, 4.779: 4, 4.768: 9, 4.766: 2, 4.639: 3, 4.508: 4, 4.776: 21, 4.778: 8, 4.788: 10, 4.8: 7, 0.0: 120, 4.77: 12, 4.617: 2, 4.781: 13, 4.785: 2, 4.64: 1, 4.765: 2, 4.796: 3, 4.595: 2, 4.583: 1, 4.665: 1, 4.805: 1, 4.771: 1, 4.706: 6, 4.774: 4, 4.764: 2, 4.813: 5, 4.81: 1, 4.789: 1, 4.786: 1, 4.787: 1, 4.777: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
