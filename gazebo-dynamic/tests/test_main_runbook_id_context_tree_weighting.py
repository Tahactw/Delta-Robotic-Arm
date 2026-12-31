"""main.py identifier context_tree_weighting profile vs RUNBOOK.md (#6562). Static."""
import ast, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def context_tree_weighting(i):
    n = len(i)
    if n <= 1: return 0.0
    c0 = Counter(); c1 = defaultdict(Counter); bits = 0.0
    for j, ch in enumerate(i):
        prev = i[j - 1] if j else ""
        p0 = (c0[ch] + 0.5) / (sum(c0.values()) + 0.5 * 27)
        cnt = c1[prev]; p1 = (cnt[ch] + 0.5) / (sum(cnt.values()) + 0.5 * 27)
        bits -= math.log2(0.5 * p0 + 0.5 * p1)
        c0[ch] += 1; cnt[ch] += 1
    return round(bits / n, 3)
class IdContextTreeWeighting(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(context_tree_weighting(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({4.574: 12, 4.922: 3, 4.866: 59, 4.885: 22, 4.656: 2, 4.826: 129, 4.632: 2, 4.726: 9, 4.666: 8, 4.765: 2, 4.78: 91, 4.738: 4, 4.762: 19, 4.797: 9, 4.847: 99, 4.825: 2, 4.668: 4, 4.804: 105, 4.461: 4, 4.851: 4, 4.736: 7, 4.591: 4, 4.719: 22, 4.772: 3, 4.95: 3, 4.582: 7, 4.717: 4, 0.0: 120, 4.902: 12, 4.722: 11, 4.489: 9, 4.799: 1, 4.819: 8, 4.622: 1, 4.603: 9, 4.73: 1, 4.8: 2, 4.935: 3, 4.827: 11, 4.767: 1, 4.698: 1, 4.594: 6, 4.855: 2, 4.377: 2, 4.919: 2, 4.347: 2, 4.606: 1, 4.619: 2, 4.552: 1, 4.731: 1, 4.857: 1, 4.68: 2, 4.809: 1, 4.923: 1, 4.444: 5, 4.764: 7, 4.673: 14, 4.561: 1, 4.487: 2, 4.672: 1, 4.737: 1, 4.761: 2, 4.794: 2, 4.802: 3, 4.735: 1, 4.641: 1, 4.696: 3, 4.777: 1, 4.66: 1, 4.854: 1, 4.645: 1, 4.638: 1, 4.881: 1, 4.821: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
