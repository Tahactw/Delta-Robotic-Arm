"""closure_report.py binop operand roots vs FILE_MAP.md (#1999). Static AST/text only."""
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
def binops():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.BinOp):
            ops[type(n.op).__name__] += 1
            roots[root(n.left)] += 1
            roots[root(n.right)] += 1
    return roots, ops
class BinOps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = binops()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'pct': 2, 'len': 3, 'ordered': 4, 'rank': 3, '100.0': 2, '1': 1, 'sum': 1, 'list': 1, 'None': 1, 'low': 1, 'stats': 4, '1.5': 1, '4.0': 1, '3.6': 1, 'format': 2, "'mm'": 1, "'>'": 1, 'count': 2}))
        self.assertEqual(self.ops, Counter({'Mult': 3, 'Add': 3, 'Div': 3, 'Sub': 6, 'BitOr': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 32)
if __name__ == "__main__":
    unittest.main()
