"""validate_world.py identifier-final distribution vs RUNBOOK.md (#3923). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class IdFinals(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(i[-1] for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'e': 187, 't': 316, 's': 206, 'h': 94, 'r': 127, 'n': 49, 'S': 12, 'Y': 3, 'E': 7, 'd': 129, '_': 5, 'g': 47, 'i': 2, 'l': 33, 'y': 11, 'v': 14, 'f': 43, 'm': 18, 'w': 8, 'p': 27, 'x': 8, 'T': 10, 'b': 15, 'c': 3, 'k': 6}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 1380)
if __name__ == "__main__":
    unittest.main()
