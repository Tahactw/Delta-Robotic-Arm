"""validate_world.py generator-expression element roots vs RUNBOOK.md (#2930). Static AST/text only."""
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
def genexps():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, gens, ifs = Counter(), 0, 0
    for n in ast.walk(tree):
        if isinstance(n, ast.GeneratorExp):
            gens += 1
            roots[root(n.elt)] += 1
            ifs += sum(len(g.ifs) for g in n.generators)
    return roots, gens, ifs
class GenExps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.gens, cls.ifs = genexps()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'e': 2, 'Constant': 9, 'report': 2, 'root': 1, 'context': 1, 'v': 4, 'ref': 1, 'k': 1, 'Path': 1, 'str': 1}))
        self.assertEqual(self.ifs, 11)
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.gens, 23)
if __name__ == "__main__":
    unittest.main()
