"""make_assets.py identifier package_merge profile vs RUNBOOK.md (#6743). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({2.4: 15, 2.0: 46, 1.5: 4, 1.667: 24, 2.857: 2, 0.0: 8, 2.571: 7, 3.0: 4, 2.333: 3, 1.0: 20, 2.667: 1, 2.9: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
