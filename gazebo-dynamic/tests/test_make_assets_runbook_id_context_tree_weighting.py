"""make_assets.py identifier context_tree_weighting profile vs RUNBOOK.md (#6563). Static."""
import ast, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({4.847: 15, 4.826: 44, 4.603: 4, 4.804: 24, 4.885: 2, 0.0: 8, 4.757: 4, 4.902: 4, 4.347: 2, 4.719: 3, 4.78: 19, 4.866: 1, 4.764: 1, 4.723: 4, 4.767: 1, 4.487: 1, 4.762: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
