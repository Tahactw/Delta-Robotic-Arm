"""metrics_report.py identifier rans profile vs FILE_MAP.md (#6654). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def rans(i):
    n = len(i); c = Counter(i)
    if len(c) <= 1: return 0.0
    q = {ch: max(1, round(256 * v / n)) for ch, v in c.items()}
    tot = sum(q.values())
    return round(sum(v * math.log2(tot / q[ch]) for ch, v in c.items()) / n, 3)
class IdRans(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(rans(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.732: 7, 3.278: 11, 3.122: 17, 2.646: 2, 2.948: 10, 3.64: 2, 3.085: 2, 3.774: 2, 2.197: 3, 1.585: 113, 2.664: 2, 3.418: 8, 2.0: 120, 3.584: 3, 2.726: 9, 2.128: 5, 3.24: 2, 2.419: 3, 0.918: 10, 3.236: 8, 3.325: 2, 2.807: 25, 2.322: 126, 2.75: 20, 2.522: 39, 2.585: 69, 3.293: 2, 3.461: 2, 1.5: 12, 3.322: 7, 3.252: 12, 3.522: 9, 3.507: 6, 3.096: 11, 3.368: 5, 3.544: 3, 3.0: 23, 3.181: 5, 3.585: 5, 2.922: 4, 2.252: 119, 3.182: 3, 3.75: 6, 3.239: 4, 3.459: 3, 2.5: 2, 1.0: 6, 2.846: 3, 0.0: 51, 2.722: 1, 2.406: 5, 1.918: 3, 1.522: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
