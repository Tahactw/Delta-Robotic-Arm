"""validate_world.py numeric literal values vs RUNBOOK.md (#2990). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def numerics():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(repr(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, (int, float))
                   and not isinstance(n.value, bool))
class Numerics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.values = numerics()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_values_exact(self):
        self.assertEqual(self.values, Counter({'0': 16, '6': 1, '2': 4, '3': 10, '4': 5, '1': 57, '80': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.values.values()), 95)
if __name__ == "__main__":
    unittest.main()
