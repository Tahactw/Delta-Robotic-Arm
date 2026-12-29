"""validate_world.py identifier-length distribution vs RUNBOOK.md (#3803). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class IdLengths(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.ids = ids
        cls.lengths = Counter(len(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({9: 37, 10: 85, 15: 9, 12: 29, 17: 11, 13: 14, 11: 14, 4: 276, 16: 4, 18: 2, 5: 219, 3: 163, 8: 73, 14: 10, 20: 8, 7: 166, 6: 179, 22: 3, 2: 23, 1: 55}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total_unique_max(self):
        self.assertEqual(len(self.ids), 1380)
        self.assertEqual(len(set(self.ids)), 214)
        self.assertEqual(max(self.lengths), 22)
if __name__ == "__main__":
    unittest.main()
