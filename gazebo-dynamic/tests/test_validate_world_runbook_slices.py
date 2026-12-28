"""validate_world.py slice bound roots vs RUNBOOK.md (#2089). Static AST/text only."""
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
def slices():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, count = Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.Slice):
            count += 1
            for part in (n.lower, n.upper, n.step):
                roots[root(part)] += 1
    return roots, count
class Slices(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.count = slices()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'len': 1, 'None': 8, '1': 1, '80': 2}))
        self.assertEqual(self.count, 4)
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 12)
if __name__ == "__main__":
    unittest.main()
