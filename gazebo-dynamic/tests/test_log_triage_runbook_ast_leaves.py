"""log_triage.py AST leaf nodes vs RUNBOOK.md (#3532). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.counts, Counter({'Constant': 372, 'alias': 14, 'arguments': 1, 'Store': 160, 'Load': 898, 'Add': 22, 'Return': 1, 'Eq': 25, 'arg': 3, 'Not': 12, 'Div': 6, 'Or': 4, 'Mult': 17, 'Gt': 6, 'Lt': 2, 'Sub': 6, 'And': 10, 'IsNot': 4, 'Is': 2, 'LtE': 2, 'GtE': 2, 'In': 2, 'NotIn': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 1572)
if __name__ == "__main__":
    unittest.main()
