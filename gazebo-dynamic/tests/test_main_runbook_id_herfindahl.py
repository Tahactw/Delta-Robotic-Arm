"""main.py identifier herfindahl concentration vs RUNBOOK.md (#4552). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def herfindahl(i):
    c = Counter(i)
    n = len(i)
    return round(sum((v / n) ** 2 for v in c.values()), 3)
class IdHerfindahl(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(herfindahl(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.278: 16, 0.089: 4, 0.167: 59, 0.143: 22, 0.16: 13, 0.25: 123, 0.153: 3, 0.222: 43, 0.28: 23, 0.125: 17, 0.5: 91, 0.112: 9, 0.122: 3, 0.184: 28, 0.2: 99, 0.156: 12, 0.136: 13, 0.14: 5, 0.333: 105, 0.093: 4, 0.21: 11, 0.091: 3, 1.0: 120, 0.259: 6, 0.111: 11, 0.375: 15, 0.1: 3, 0.139: 1, 0.12: 3, 0.36: 3, 0.44: 2, 0.312: 2, 0.188: 4, 0.181: 1, 0.101: 1, 0.08: 6, 0.157: 2, 0.124: 1, 0.306: 5, 0.265: 1, 0.556: 2, 0.11: 1, 0.224: 1, 0.099: 1, 0.148: 2, 0.18: 1, 0.107: 1, 0.102: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
