"""closure_report.py unary operand roots vs FILE_MAP.md (#2030). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.roots, Counter({'values': 2, 'paths': 1}))
        self.assertEqual(self.ops, Counter({'Not': 3}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 3)
if __name__ == "__main__":
    unittest.main()
