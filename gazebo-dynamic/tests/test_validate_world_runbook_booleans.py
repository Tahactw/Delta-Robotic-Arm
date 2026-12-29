"""validate_world.py boolean literal values vs RUNBOOK.md (#3080). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def booleans():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(repr(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, bool))
class Booleans(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.values = booleans()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_values_exact(self):
        self.assertEqual(self.values, Counter({'False': 2, 'True': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.values.values()), 4)
if __name__ == "__main__":
    unittest.main()
