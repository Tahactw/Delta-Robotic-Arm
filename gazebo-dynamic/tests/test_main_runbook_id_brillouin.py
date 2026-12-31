"""main.py identifier brillouin profile vs RUNBOOK.md (#5512). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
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
        self.assertEqual(self.counts, Counter({0.865: 16, 1.681: 4, 1.097: 59, 1.218: 22, 1.268: 10, 0.795: 123, 1.473: 2, 0.981: 43, 0.819: 23, 1.492: 5, 0.347: 91, 1.622: 5, 1.552: 3, 1.119: 28, 1.575: 4, 0.957: 99, 1.239: 12, 1.345: 13, 1.402: 5, 0.597: 105, 1.721: 4, 1.146: 11, 1.591: 3, 0.0: 120, 1.326: 12, 1.069: 6, 1.55: 9, 1.302: 2, 0.621: 15, 1.331: 1, 1.51: 3, 1.435: 1, 1.441: 3, 0.68: 3, 0.599: 2, 1.422: 2, 0.928: 2, 1.152: 4, 1.401: 1, 1.309: 1, 1.628: 1, 1.923: 6, 1.365: 2, 1.465: 1, 0.863: 5, 0.962: 1, 0.366: 2, 1.75: 1, 1.02: 1, 1.768: 1, 1.459: 1, 1.262: 1, 1.437: 1, 1.528: 1, 1.651: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
