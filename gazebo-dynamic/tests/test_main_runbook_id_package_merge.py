"""main.py identifier package_merge profile vs RUNBOOK.md (#6742). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def package_merge(i):
    n = len(i); c = Counter(i)
    if len(c) <= 1: return 0.0
    L = 5
    leaves = [(v, {ch: 1}) for ch, v in sorted(c.items(), key=lambda kv: kv[1])]
    cur = leaves[:]
    for _ in range(L - 1):
        packaged = []
        for j in range(0, len(cur) - 1, 2):
            w = cur[j][0] + cur[j + 1][0]
            d = dict(cur[j][1])
            for k, v in cur[j + 1][1].items(): d[k] = d.get(k, 0) + v
            packaged.append((w, d))
        cur = sorted(leaves + packaged, key=lambda x: x[0])
    lengths = Counter()
    for w, d in cur[:2 * len(c) - 2]:
        for k, v in d.items(): lengths[k] += v
    return round(sum(c[ch] * lengths[ch] for ch in c) / n, 3)
class IdPackageMerge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(package_merge(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.0: 164, 3.615: 4, 2.667: 60, 2.857: 22, 2.778: 10, 3.0: 34, 2.333: 49, 3.167: 5, 1.0: 93, 3.357: 5, 3.143: 3, 2.571: 28, 3.308: 4, 2.4: 99, 2.75: 12, 1.667: 105, 3.533: 4, 2.444: 11, 3.545: 3, 0.0: 120, 3.333: 9, 2.8: 2, 1.5: 15, 2.9: 1, 3.4: 4, 3.2: 3, 1.6: 3, 1.4: 2, 3.222: 2, 2.5: 4, 2.917: 1, 3.462: 1, 3.85: 6, 2.909: 2, 3.182: 1, 1.857: 5, 2.143: 1, 2.286: 1, 3.5: 1, 2.7: 1, 2.923: 1, 3.364: 1, 3.429: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
