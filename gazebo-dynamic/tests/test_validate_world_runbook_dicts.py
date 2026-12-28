"""validate_world.py dict literal sizes/key roots vs RUNBOOK.md (#2750). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def root(e):
    if e is None:
        return "**"
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return type(e).__name__
def dicts():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sizes, roots = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Dict):
            sizes[len(n.keys)] += 1
            for k in n.keys:
                roots[root(k)] += 1
    return roots, sizes
class Dicts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.sizes = dicts()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'Constant': 67, '**': 1}))
        self.assertEqual(self.sizes, Counter({51: 1, 0: 1, 2: 2, 3: 1, 10: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.sizes.values()), 6)
if __name__ == "__main__":
    unittest.main()
