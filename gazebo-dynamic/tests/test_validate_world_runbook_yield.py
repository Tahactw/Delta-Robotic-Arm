"""validate_world.py yield value roots vs RUNBOOK.md (#2179). Static AST/text only."""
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
def yields():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, kinds = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, (ast.Yield, ast.YieldFrom)):
            kinds[type(n).__name__] += 1
            roots[root(n.value)] += 1
    return roots, kinds
class Yields(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.kinds = yields()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({}))
        self.assertEqual(self.kinds, Counter({}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 0)
if __name__ == "__main__":
    unittest.main()
