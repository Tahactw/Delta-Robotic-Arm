"""main.py identifier efron_thisted profile vs RUNBOOK.md (#5812). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def efron_thisted(i):
    c = Counter(i)
    return round(len(c) + list(c.values()).count(1), 3)
class IdEfronThisted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(efron_thisted(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({6: 126, 23: 4, 12: 72, 14: 24, 8: 124, 15: 22, 9: 46, 7: 23, 4: 94, 20: 9, 13: 21, 11: 37, 17: 7, 10: 114, 21: 4, 22: 3, 2: 120, 16: 14, 18: 11, 5: 17, 26: 6, 3: 2, 19: 3}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
