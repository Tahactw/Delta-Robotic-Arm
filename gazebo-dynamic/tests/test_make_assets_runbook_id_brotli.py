"""make_assets.py identifier brotli profile vs RUNBOOK.md (#6953). Static."""
import ast, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({4.755: 114, 4.781: 4, 0.0: 8, 4.77: 6, 4.595: 2, 4.765: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
