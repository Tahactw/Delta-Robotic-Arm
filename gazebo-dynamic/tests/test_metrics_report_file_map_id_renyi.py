"""metrics_report.py identifier renyi profile vs FILE_MAP.md (#5574). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def renyi(i):
    c = Counter(i); n = len(i)
    return round(-math.log(sum((v / n) ** 2 for v in c.values())), 3)
class IdRenyi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(renyi(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.851: 7, 2.231: 11, 2.12: 17, 1.715: 2, 1.997: 10, 2.472: 2, 2.079: 25, 2.583: 2, 1.45: 3, 1.099: 113, 1.751: 2, 2.331: 8, 1.386: 118, 2.408: 3, 1.829: 9, 1.327: 5, 2.197: 14, 1.561: 3, 0.588: 10, 2.187: 10, 1.946: 25, 1.609: 126, 1.856: 20, 1.695: 39, 1.792: 69, 2.17: 2, 2.315: 2, 0.981: 12, 2.303: 7, 2.388: 9, 2.372: 6, 2.088: 11, 2.282: 5, 2.36: 3, 2.085: 5, 2.485: 5, 1.966: 4, 1.504: 119, 2.1: 3, 2.549: 6, 2.185: 4, 2.398: 3, 1.674: 2, 1.163: 2, 0.693: 6, 1.833: 4, -0.0: 51, 1.52: 5, 1.281: 3, 1.022: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
