"""metrics_report.py identifier package_merge profile vs FILE_MAP.md (#6744). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({2.818: 7, 3.364: 11, 3.2: 17, 2.7: 2, 3.0: 37, 3.667: 7, 3.167: 2, 3.8: 2, 2.222: 3, 1.667: 113, 2.727: 2, 3.5: 10, 2.0: 123, 3.65: 3, 2.778: 9, 2.143: 5, 3.267: 2, 2.444: 3, 1.0: 16, 3.286: 8, 3.357: 2, 2.857: 25, 2.4: 126, 2.75: 20, 2.571: 39, 2.667: 69, 3.353: 2, 1.5: 12, 3.4: 7, 3.333: 12, 3.571: 9, 3.533: 6, 3.182: 11, 3.429: 5, 3.6: 3, 3.231: 5, 2.333: 119, 3.214: 3, 3.75: 6, 3.308: 4, 3.545: 3, 2.5: 7, 2.9: 3, 0.0: 51, 2.8: 1, 1.6: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
