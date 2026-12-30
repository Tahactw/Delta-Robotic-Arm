"""metrics_report.py identifier chao_shen profile vs FILE_MAP.md (#5874). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({2.374: 7, 4.008: 11, 3.806: 17, 2.574: 2, 3.581: 10, 3.907: 2, 2.945: 2, 4.658: 2, 1.877: 3, 0.0: 546, 2.391: 2, 4.191: 8, 3.074: 3, 2.781: 9, 2.324: 5, 2.829: 2, 2.319: 3, 1.066: 10, 2.947: 8, 3.36: 2, 3.327: 20, 3.036: 39, 2.89: 2, 3.026: 2, 1.763: 12, 3.423: 12, 3.758: 9, 3.446: 6, 3.232: 11, 2.695: 5, 2.839: 3, 3.19: 5, 3.019: 4, 2.694: 119, 2.973: 3, 4.045: 6, 3.127: 4, 2.511: 2, 2.104: 2, 3.159: 3, 2.521: 1, 2.642: 5, 1.822: 3, 1.357: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
