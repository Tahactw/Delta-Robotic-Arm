"""validate_world.py AST child-count distribution vs RUNBOOK.md (#3593). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class AstBranches(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.child_counts = Counter(
            len(list(ast.iter_child_nodes(x))) for x in ast.walk(tree))
        cls.branching = sum(v for k, v in cls.child_counts.items()
                            if k > 1)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_child_counts_exact(self):
        self.assertEqual(self.child_counts, Counter({35: 1, 1: 1397, 2: 756, 3: 352, 6: 21, 16: 1, 9: 5, 5: 16, 36: 1, 7: 5, 10: 5, 0: 2143, 8: 3, 102: 1, 11: 1, 4: 40, 12: 1, 20: 2, 14: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_branching_total(self):
        self.assertEqual(self.branching, 1212)
if __name__ == "__main__":
    unittest.main()
