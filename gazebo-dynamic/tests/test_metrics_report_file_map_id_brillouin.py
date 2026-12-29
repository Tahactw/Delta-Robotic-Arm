"""metrics_report.py identifier brillouin profile vs FILE_MAP.md (#5514). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def brillouin(i):
    c = Counter(i); n = len(i)
    return round((math.lgamma(n + 1) - sum(math.lgamma(v + 1) for v in c.values())) / n, 3)
class IdBrillouin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(brillouin(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.339: 7, 1.528: 11, 1.441: 17, 1.262: 2, 1.345: 10, 1.768: 4, 1.492: 2, 1.814: 2, 1.069: 3, 0.597: 113, 1.302: 3, 1.608: 8, 0.795: 118, 1.854: 3, 1.268: 9, 0.962: 5, 1.629: 2, 1.146: 3, 0.366: 10, 1.601: 8, 1.622: 2, 1.218: 25, 0.957: 126, 1.239: 20, 1.119: 39, 1.097: 69, 1.679: 2, 0.621: 12, 1.51: 7, 1.55: 12, 1.7: 9, 1.721: 6, 1.465: 11, 1.792: 5, 1.911: 3, 1.326: 23, 1.544: 5, 1.666: 5, 1.372: 4, 0.981: 119, 1.572: 3, 1.83: 6, 1.575: 4, 1.591: 3, 1.152: 2, 0.928: 2, 0.347: 6, 1.331: 3, 0.0: 51, 1.102: 5, 0.865: 3, 0.68: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
