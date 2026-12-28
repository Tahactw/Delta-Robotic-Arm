"""validate_world.py None literal count vs RUNBOOK.md (#3110). Static AST/text only."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class Nones(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.total = sum(1 for x in ast.walk(tree)
                        if isinstance(x, ast.Constant) and x.value is None)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_total_exact(self):
        self.assertEqual(self.total, 41)
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_nonnegative(self):
        self.assertGreaterEqual(self.total, 0)
if __name__ == "__main__":
    unittest.main()
