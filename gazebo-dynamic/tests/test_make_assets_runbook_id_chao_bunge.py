"""make_assets.py identifier chao_bunge profile vs RUNBOOK.md (#5753). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def chao_bunge(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    num = sum(k * k * vals.count(k) for k in range(1, 11))
    den = sum(k * (k - 1) * vals.count(k) for k in range(1, 11))
    if den == 0: return float(S)
    return round(S + vals.count(1) ** 2 * num / den, 3)
class IdChaoBunge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(chao_bunge(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({5.0: 15, 4.0: 44, 15.0: 4, 3.0: 24, 7.0: 2, 1.0: 8, 118.5: 7, 8.0: 4, 31.667: 2, 69.0: 3, 2.0: 19, 6.0: 1, 138.667: 4, 4.5: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
