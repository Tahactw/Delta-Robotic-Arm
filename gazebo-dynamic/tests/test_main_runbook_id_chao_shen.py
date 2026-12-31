"""main.py identifier chao_shen profile vs RUNBOOK.md (#5872). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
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
        self.assertEqual(self.counts, Counter({1.822: 16, 4.359: 4, 0.0: 639, 2.781: 10, 2.682: 2, 2.694: 43, 2.282: 23, 2.945: 5, 3.36: 5, 2.665: 3, 3.036: 28, 3.127: 4, 3.327: 12, 3.581: 13, 2.745: 5, 3.446: 4, 2.319: 11, 2.401: 6, 3.423: 9, 2.521: 2, 1.763: 15, 3.159: 1, 2.585: 1, 3.806: 3, 1.357: 3, 1.49: 2, 2.104: 2, 2.511: 4, 2.605: 1, 2.289: 1, 3.598: 1, 3.506: 6, 2.801: 2, 3.232: 1, 1.68: 5, 2.324: 1, 1.066: 2, 2.72: 1, 2.197: 1, 3.026: 1, 2.833: 1, 2.574: 1, 2.485: 1, 4.008: 1, 3.293: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
