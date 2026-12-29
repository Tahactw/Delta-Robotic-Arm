"""main.py identifier theil entropy index vs RUNBOOK.md (#4642). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def theil(i):
    c = list(Counter(i).values())
    mu = sum(c) / len(c)
    return round(sum((v / mu) * math.log(v / mu) for v in c) / len(c), 3)
class IdTheil(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(theil(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.057: 29, 0.027: 4, 0.0: 639, 0.152: 2, 0.049: 52, 0.054: 27, 0.059: 26, 0.093: 5, 0.053: 3, 0.044: 31, 0.058: 4, 0.04: 12, 0.036: 13, 0.06: 6, 0.115: 11, 0.211: 6, 0.106: 1, 0.033: 3, 0.148: 2, 0.223: 2, 0.1: 1, 0.126: 1, 0.046: 1, 0.085: 6, 0.107: 2, 0.051: 1, 0.109: 5, 0.134: 1, 0.095: 1, 0.086: 1, 0.139: 1, 0.112: 1, 0.088: 1, 0.031: 1, 0.056: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
