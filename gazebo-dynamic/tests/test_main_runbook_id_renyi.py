"""main.py identifier renyi profile vs RUNBOOK.md (#5572). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({1.281: 16, 2.422: 4, 1.792: 59, 1.946: 22, 1.829: 10, 1.386: 123, 1.877: 2, 1.504: 43, 1.273: 23, 2.079: 17, 0.693: 91, 2.187: 5, 2.1: 3, 1.695: 28, 2.185: 4, 1.609: 99, 1.856: 12, 1.997: 13, 1.963: 5, 1.099: 105, 2.372: 4, 1.561: 11, 2.398: 3, -0.0: 120, 1.35: 6, 2.197: 11, 1.833: 3, 0.981: 15, 2.303: 3, 1.974: 1, 2.12: 3, 1.022: 3, 0.821: 2, 1.163: 2, 1.674: 4, 1.879: 1, 1.712: 1, 2.297: 1, 2.526: 6, 1.851: 2, 2.088: 1, 1.184: 5, 1.327: 1, 0.588: 2, 2.207: 1, 1.494: 1, 2.315: 1, 1.911: 2, 1.715: 1, 2.231: 1, 2.282: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
