"""metrics_report.py identifier brotli profile vs FILE_MAP.md (#6954). Static."""
import ast, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({4.783: 7, 4.764: 11, 4.765: 18, 4.637: 2, 4.766: 13, 4.762: 4, 4.772: 119, 4.8: 3, 4.755: 527, 4.792: 2, 4.786: 8, 4.77: 51, 4.782: 2, 4.788: 3, 4.664: 4, 4.768: 29, 4.604: 2, 4.695: 2, 4.781: 9, 4.763: 15, 4.769: 3, 4.774: 11, 4.733: 5, 4.748: 3, 4.776: 10, 4.784: 7, 4.602: 6, 4.779: 4, 4.583: 2, 4.595: 2, 0.0: 51, 4.617: 1, 4.793: 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
