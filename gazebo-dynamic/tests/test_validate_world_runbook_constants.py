"""validate_world.py constant literal value types vs RUNBOOK.md (#2810). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(type(n.value).__name__ for n in ast.walk(tree)
                   if isinstance(n, ast.Constant))
class Constants(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.types = constants()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_types_exact(self):
        self.assertEqual(self.types, Counter({'str': 353, 'NoneType': 41, 'bool': 4, 'int': 95, 'bytes': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.types.values()), 494)
if __name__ == "__main__":
    unittest.main()
