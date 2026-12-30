"""main.py identifier hapax distribution vs RUNBOOK.md (#4432). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
class IdHapax(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        freq = Counter(ids)
        hapax = [i for i, c in freq.items() if c == 1]
        cls.counts = Counter(len(i) for i in hapax)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({6: 11, 3: 3, 14: 3, 10: 6, 8: 7, 7: 8, 4: 11, 12: 4, 15: 1, 5: 10, 9: 1, 13: 4, 2: 2, 11: 4, 20: 1, 18: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 77)
if __name__ == "__main__":
    unittest.main()
