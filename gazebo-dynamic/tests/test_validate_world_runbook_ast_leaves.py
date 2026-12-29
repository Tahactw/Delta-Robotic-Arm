"""validate_world.py AST leaf nodes vs RUNBOOK.md (#3533). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class AstLeaves(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        leaves = [x for x in ast.walk(tree)
                  if not list(ast.iter_child_nodes(x))]
        cls.counts = Counter(type(x).__name__ for x in leaves)
        cls.total = len(leaves)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'Constant': 494, 'alias': 20, 'arguments': 1, 'Store': 201, 'Load': 1233, 'Dict': 1, 'Eq': 26, 'arg': 7, 'Break': 1, 'IsNot': 17, 'Not': 15, 'In': 14, 'NotEq': 2, 'And': 27, 'Continue': 10, 'Return': 4, 'NotIn': 9, 'Div': 31, 'Add': 2, 'Or': 15, 'Is': 3, 'Gt': 3, 'BitOr': 2, 'USub': 1, 'LtE': 2, 'Lt': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 2143)
if __name__ == "__main__":
    unittest.main()
