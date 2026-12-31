"""main.py identifier rans profile vs RUNBOOK.md (#6652). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({1.918: 16, 3.547: 4, 2.585: 59, 2.807: 22, 2.726: 10, 2.0: 125, 2.95: 2, 2.252: 43, 1.922: 23, 3.085: 5, 1.0: 91, 3.325: 5, 3.093: 3, 2.522: 28, 3.239: 4, 2.322: 99, 2.75: 12, 2.948: 13, 2.914: 5, 1.585: 105, 3.507: 4, 2.419: 11, 3.459: 3, 0.0: 120, 3.0: 12, 2.281: 6, 3.252: 9, 2.722: 2, 1.5: 15, 2.846: 1, 3.322: 4, 2.918: 1, 3.122: 3, 1.522: 3, 1.371: 2, 3.17: 2, 2.5: 4, 2.855: 1, 2.626: 1, 3.393: 1, 3.784: 6, 2.845: 2, 3.096: 1, 1.842: 5, 2.128: 1, 0.918: 2, 2.236: 1, 3.461: 1, 2.969: 1, 2.646: 1, 2.873: 1, 3.278: 1, 3.379: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
