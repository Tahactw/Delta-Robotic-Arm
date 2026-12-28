"""closure_report.py bool-op operand roots vs FILE_MAP.md (#1939). Static AST/text only."""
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
def boolops():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.BoolOp):
            ops[type(n.op).__name__] += 1
            for v in n.values:
                roots[root(v)] += 1
    return roots, ops
class BoolOps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = boolops()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'args': 1, 'default_paths': 1, 'reader': 1, 'COLUMN': 2, "''": 1}))
        self.assertEqual(self.ops, Counter({'Or': 3}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 6)
if __name__ == "__main__":
    unittest.main()
