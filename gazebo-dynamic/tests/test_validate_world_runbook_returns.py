"""validate_world.py return value roots vs RUNBOOK.md (#2239). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def root(e):
    if e is None:
        return "None"
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def returns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Return))
class Returns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = returns()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'found': 4, 'reversed': 1, 'paths': 1, 'report': 5, 'lines': 1, 'parser': 1, 'deficient': 1, 'self': 1, 'None': 7, 'candidates': 2, 'element': 1, 'element_path': 1, '2': 1, 'path': 1, 'candidate': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 30)
if __name__ == "__main__":
    unittest.main()
