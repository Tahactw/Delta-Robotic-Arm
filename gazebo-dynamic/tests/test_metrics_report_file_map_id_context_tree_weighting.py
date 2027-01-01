"""metrics_report.py identifier context_tree_weighting profile vs FILE_MAP.md (#6564). Static."""
import ast, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({4.658: 13, 4.882: 11, 4.853: 6, 4.576: 2, 4.822: 3, 4.905: 2, 4.762: 6, 4.956: 2, 4.487: 18, 4.804: 113, 4.612: 2, 4.9: 2, 4.826: 118, 4.795: 3, 4.738: 3, 4.557: 2, 4.753: 2, 4.588: 3, 4.722: 6, 4.799: 2, 4.885: 34, 4.854: 4, 4.847: 126, 4.8: 15, 4.764: 20, 4.866: 69, 4.632: 2, 4.731: 2, 4.603: 9, 4.935: 7, 4.837: 9, 4.858: 6, 4.807: 10, 4.667: 5, 4.684: 3, 4.775: 6, 4.901: 3, 4.902: 26, 4.767: 9, 4.964: 5, 4.594: 3, 4.77: 2, 4.832: 3, 4.726: 76, 4.747: 3, 4.928: 6, 4.802: 8, 4.95: 3, 4.761: 11, 4.719: 8, 4.606: 2, 4.347: 2, 4.78: 6, 4.725: 3, 4.564: 3, 4.859: 7, 4.828: 3, 0.0: 51, 4.717: 33, 4.819: 3, 4.622: 1, 4.63: 1, 4.625: 4, 4.574: 3, 4.83: 1, 4.797: 1, 4.809: 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
