"""validate_world.py list literal sizes/element roots vs RUNBOOK.md (#2720). Static AST/text only."""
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
    return type(e).__name__
def lists():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sizes, roots = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.List):
            sizes[len(n.elts)] += 1
            for e in n.elts:
                roots[root(e)] += 1
    return roots, sizes
class Lists(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.sizes = lists()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'script_dir': 1, 'Path': 6, 'self': 5, 'model_paths': 1, 'env_paths': 2, 'plugin_paths': 1, 'path': 2, 'value': 3, 'model_name': 3, 'root': 1}))
        self.assertEqual(self.sizes, Counter({0: 12, 3: 1, 8: 1, 5: 1, 2: 2, 1: 1, 4: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.sizes.values()), 19)
if __name__ == "__main__":
    unittest.main()
