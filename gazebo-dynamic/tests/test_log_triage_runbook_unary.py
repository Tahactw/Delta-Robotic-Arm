"""log_triage.py unary operand roots vs RUNBOOK.md (#2028). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def root(e):
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def unary():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.UnaryOp):
            ops[type(n.op).__name__] += 1
            roots[root(n.operand)] += 1
    return roots, ops
class Unary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = unary()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'value': 2, 'path': 2, 'isinstance': 2, 'rows': 1, 'seeds': 1, 'r': 2, 'bad': 1, 'c': 1}))
        self.assertEqual(self.ops, Counter({'Not': 12}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 12)
if __name__ == "__main__":
    unittest.main()
