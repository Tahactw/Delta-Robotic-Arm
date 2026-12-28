"""validate_world.py starred operand roots vs RUNBOOK.md (#2119). Static AST/text only."""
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
def starred():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ctx = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Starred):
            roots[root(n.value)] += 1
            ctx[type(n.ctx).__name__] += 1
    return roots, ctx
class Starred(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ctx = starred()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'model_paths': 1, 'env_paths': 2, 'plugin_paths': 1, 'tail': 5}))
        self.assertEqual(self.ctx, Counter({'Load': 9}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 9)
if __name__ == "__main__":
    unittest.main()
