"""validate_world.py identifier-initial distribution vs RUNBOOK.md (#3893). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class IdInitials(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(i[0] for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'R': 13, 'F': 4, 'd': 13, 'e': 156, 'v': 78, 'r': 184, 'b': 6, 'm': 40, 'S': 11, 'B': 2, 'N': 8, 'P': 42, 'C': 3, 'a': 90, 's': 123, '_': 10, 'i': 57, 'c': 78, 'A': 2, 'I': 4, 'k': 18, 'p': 125, 'l': 76, 'j': 15, 'n': 37, 'w': 19, 'f': 24, 'O': 13, 'E': 18, 't': 69, 'g': 24, 'u': 13, 'V': 3, 'o': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 1380)
if __name__ == "__main__":
    unittest.main()
