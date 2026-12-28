"""validate_world.py while-loop test roots vs RUNBOOK.md (#2540). Static AST/text only."""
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
def whiles():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.test) for n in ast.walk(tree)
                   if isinstance(n, ast.While))
class Whiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = whiles()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'current': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 1)
if __name__ == "__main__":
    unittest.main()
