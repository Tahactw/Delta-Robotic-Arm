"""validate_world.py AST node total-degree vs RUNBOOK.md (#3773). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class AstDegrees(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.degrees = Counter(
            len(list(ast.iter_child_nodes(x))) + (0 if x is tree else 1)
            for x in ast.walk(tree))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_degrees_exact(self):
        self.assertEqual(self.degrees, Counter({35: 1, 2: 1397, 3: 756, 4: 352, 7: 21, 17: 1, 10: 5, 6: 16, 37: 1, 8: 5, 11: 5, 1: 2143, 9: 3, 103: 1, 12: 1, 5: 40, 13: 1, 21: 2, 15: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.degrees.values()), 4752)
        self.assertEqual(max(self.degrees), 103)
if __name__ == "__main__":
    unittest.main()
