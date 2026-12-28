"""validate_world.py string literal lengths vs RUNBOOK.md (#3020). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def strings():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(len(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, str))
class Strings(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lengths = strings()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({1574: 1, 5: 47, 4: 35, 6: 38, 9: 16, 12: 4, 7: 15, 18: 3, 17: 5, 8: 26, 10: 9, 3: 30, 2: 13, 14: 10, 11: 8, 13: 9, 16: 4, 21: 4, 35: 1, 23: 5, 48: 1, 0: 13, 214: 1, 19: 1, 1: 20, 69: 1, 29: 2, 44: 1, 89: 1, 116: 1, 42: 3, 56: 1, 64: 1, 38: 2, 26: 3, 58: 1, 33: 1, 15: 4, 20: 2, 25: 2, 28: 1, 30: 1, 27: 1, 34: 1, 24: 3, 40: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.lengths.values()), 353)
if __name__ == "__main__":
    unittest.main()
