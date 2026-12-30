"""main.py identifier kurtosis profile vs RUNBOOK.md (#4762). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def kurtosis(i):
    c = list(Counter(i).values())
    mu = sum(c) / len(c)
    var = sum((v - mu) ** 2 for v in c) / len(c)
    if var == 0:
        return 0.0
    return round((sum((v - mu) ** 4 for v in c) / len(c)) / (var ** 2) - 3, 3)
class IdKurtosis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(kurtosis(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({-2.0: 19, 7.091: 4, 0.0: 639, -1.1: 10, 1.84: 2, 0.25: 55, -0.667: 27, -1.5: 29, 2.806: 5, -1.95: 3, 1.2: 34, -1.238: 4, 2.167: 12, 3.143: 14, -1.733: 5, -0.367: 11, -1.917: 2, 4.125: 3, -0.25: 1, -1.453: 1, 0.722: 1, 1.453: 6, 0.86: 2, -0.214: 2, -1.372: 5, 1.614: 1, -1.833: 1, -0.24: 1, 0.234: 1, -0.739: 1, 5.111: 1, -0.958: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
