"""closure_report.py subscript index roots vs FILE_MAP.md (#1907). Static AST/text only."""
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
def subscript_roots():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.slice) for n in ast.walk(tree)
                   if isinstance(n, ast.Subscript))
class SubscriptRoots(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = subscript_roots()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'float': 4, 'str': 5, "'p95'": 3, '0': 1, 'int': 1, 'low': 2, 'path': 1, "'n'": 3, "'breaches'": 2, "'max'": 3, 't': 1, 'digest': 2, 'high': 1, "'mean'": 2}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 31)
if __name__ == "__main__":
    unittest.main()
