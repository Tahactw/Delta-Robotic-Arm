"""validate_world.py tuple literal sizes/element roots vs RUNBOOK.md (#2690). Static AST/text only."""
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
def tuples():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sizes, roots = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Tuple):
            sizes[len(n.elts)] += 1
            for e in n.elts:
                roots[root(e)] += 1
    return roots, sizes
class Tuples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.sizes = tuples()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'str': 3, 'Optional': 1, '_parent_id': 2, 'group': 1, 'model_name': 2, 'tail': 1, 'parts': 2, 'int': 3, 'ET': 2, 'tuple': 1, 'list': 1, 'tag': 1, 'name': 2, "'parent'": 1, "'child'": 1, 'attr': 1, 'value': 1, 'lower_node': 1, 'upper_node': 1, 'limit': 2, "'uri'": 1, "'href'": 1, 'line': 1, 'column': 1, "'http://'": 1, "'https://'": 1, 'root': 1, "'.so'": 1, "'.dylib'": 1, "'.dll'": 1, 'None': 2, 'item': 2, "''": 1, "'.'": 1, 'OSError': 1, 'ValueError': 1, 'id': 1, 'element': 1, 'k': 1, 'v': 1}))
        self.assertEqual(self.sizes, Counter({2: 20, 3: 4}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.sizes.values()), 24)
if __name__ == "__main__":
    unittest.main()
