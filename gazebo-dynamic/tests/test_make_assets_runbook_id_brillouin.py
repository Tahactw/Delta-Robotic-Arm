"""make_assets.py identifier brillouin profile vs RUNBOOK.md (#5513). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({0.957: 15, 0.795: 44, 0.621: 4, 0.597: 24, 1.218: 2, 0.0: 8, 1.119: 7, 1.326: 4, 0.928: 2, 0.981: 3, 0.347: 19, 1.097: 1, 1.331: 4, 0.366: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
