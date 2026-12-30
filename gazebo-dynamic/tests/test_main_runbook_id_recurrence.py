"""main.py identifier recurrence profile vs RUNBOOK.md (#5302). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def recurrence(i):
    c = Counter(i)
    return round(sum(v for v in c.values() if v > 1) / len(i), 3)
class IdRecurrence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(recurrence(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.667: 20, 0.154: 4, 0.0: 639, 0.444: 16, 0.571: 3, 0.333: 52, 0.4: 27, 0.5: 27, 0.357: 5, 0.714: 8, 0.286: 28, 0.462: 5, 0.25: 12, 0.222: 13, 0.545: 5, 0.556: 11, 0.6: 4, 0.3: 1, 0.2: 3, 0.8: 4, 0.583: 1, 0.308: 1, 0.45: 6, 0.455: 2, 0.364: 1, 0.429: 2, 0.611: 1, 0.692: 1, 0.182: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
