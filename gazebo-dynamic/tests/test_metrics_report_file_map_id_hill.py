"""metrics_report.py identifier hill profile vs FILE_MAP.md (#5124). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def hill(i):
    c = Counter(i); n = len(i)
    return round(math.exp(-sum((v / n) * math.log(v / n) for v in c.values())), 3)
class IdHill(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(hill(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({6.644: 7, 9.698: 11, 8.706: 17, 6.261: 2, 7.715: 10, 12.469: 2, 8.485: 2, 13.676: 2, 4.586: 3, 3.0: 113, 6.336: 2, 10.691: 8, 4.0: 120, 11.994: 3, 6.614: 9, 4.371: 5, 9.449: 2, 5.349: 3, 1.89: 10, 9.421: 8, 10.02: 2, 7.0: 25, 5.0: 126, 6.727: 20, 5.742: 39, 6.0: 69, 9.8: 2, 11.014: 2, 2.828: 12, 10.0: 7, 9.524: 12, 11.485: 9, 11.368: 6, 8.549: 11, 10.325: 5, 11.66: 3, 8.0: 23, 9.068: 5, 12.0: 5, 7.579: 4, 4.762: 119, 9.076: 3, 13.454: 6, 9.441: 4, 11.0: 3, 5.657: 2, 2.0: 6, 7.192: 3, 1.0: 51, 6.598: 1, 5.299: 5, 3.78: 3, 2.872: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
