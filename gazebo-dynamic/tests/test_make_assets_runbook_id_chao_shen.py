"""make_assets.py identifier chao_shen profile vs RUNBOOK.md (#5873). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def chao_shen(i):
    c = Counter(i); vals = list(c.values()); n = len(i)
    f1 = vals.count(1); C = 1 - f1 / n
    total = 0.0
    for v in vals:
        p = C * v / n; den = 1 - (1 - p) ** n
        if den > 0: total += -p * math.log(p) / den
    return round(total, 3)
class IdChaoShen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(chao_shen(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.0: 117, 1.763: 4, 3.036: 7, 2.104: 2, 2.694: 3, 3.159: 4, 1.066: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
