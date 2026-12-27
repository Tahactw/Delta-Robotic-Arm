"""validate_world.py subscript index roots vs RUNBOOK.md (#1906). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.roots, Counter({'str': 9, 'Path': 16, 'Reference': 1, 'ET': 2, 'int': 4, 'tuple': 1, 'set': 1, 'len': 1, 'element': 1, 'float': 1, 'FileReport': 1, 'Iterable': 1, '0': 3, '1:': 1, 'id': 1, '-1': 1, "'filename'": 1, 'name': 1, '1': 1, '2': 1, 'attr': 1, ':80': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 52)
if __name__ == "__main__":
    unittest.main()
