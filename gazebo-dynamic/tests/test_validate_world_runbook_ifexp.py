"""validate_world.py conditional branch roots vs RUNBOOK.md (#2059). Static AST/text only."""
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
def ifexp():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, count = Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.IfExp):
            count += 1
            roots[root(n.body)] += 1
            roots[root(n.orelse)] += 1
    return roots, count
class IfExp(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.count = ifexp()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'1': 1, '0': 1, 'parent': 1, 'None': 5, 'child': 1, 'set': 1, "'OK'": 1, "'INVALID'": 1, 'list': 1, 'path': 1, 'line': 1, "''": 1, 'float': 2, 'parent_model': 1, '[]': 1}))
        self.assertEqual(self.count, 10)
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 20)
if __name__ == "__main__":
    unittest.main()
