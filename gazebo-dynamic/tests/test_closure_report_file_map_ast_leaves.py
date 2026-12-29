"""closure_report.py AST leaf nodes vs FILE_MAP.md (#3534). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({'Constant': 146, 'alias': 9, 'arguments': 3, 'Store': 43, 'Load': 308, 'Dict': 2, 'Eq': 7, 'Not': 3, 'Mult': 3, 'Add': 5, 'Gt': 2, 'Lt': 3, 'Or': 3, 'Div': 3, 'Sub': 6, 'In': 1, 'BitOr': 1, 'Is': 1, 'NotIn': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 550)
if __name__ == "__main__":
    unittest.main()
