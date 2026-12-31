"""main.py identifier dominance profile vs RUNBOOK.md (#5002). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def dominance(i):
    c = list(Counter(i).values())
    return round(max(c) / sum(c), 3)
class IdDominance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(dominance(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.333: 175, 0.154: 9, 0.167: 75, 0.143: 26, 0.222: 23, 0.25: 141, 0.286: 31, 0.4: 26, 0.5: 108, 0.214: 5, 0.2: 105, 0.182: 7, 0.133: 4, 0.091: 3, 1.0: 120, 0.125: 12, 0.444: 6, 0.3: 2, 0.1: 3, 0.6: 2, 0.111: 2, 0.15: 6, 0.273: 2, 0.429: 6, 0.667: 2, 0.231: 2}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
