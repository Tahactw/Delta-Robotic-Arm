"""main.py identifier palma ratio vs RUNBOOK.md (#4672). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def palma(i):
    c = sorted(Counter(i).values())
    total = sum(c)
    n = len(c)
    bottom = sum(c[:max(1, math.ceil(0.4 * n))])
    top = sum(c[n - max(1, math.ceil(0.1 * n)):])
    return round((top / total) / (bottom / total), 3)
class IdPalma(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(palma(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.0: 331, 0.6: 4, 0.333: 81, 0.667: 59, 0.5: 372, 0.8: 6, 0.4: 3, 0.25: 17, 1.333: 6, 0.75: 6, 1.5: 8, 2.0: 4, 0.833: 6}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
