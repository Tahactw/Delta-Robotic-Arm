"""validate_world.py if statement test roots vs RUNBOOK.md (#2510). Static AST/text only."""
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
def ifs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.test) for n in ast.walk(tree)
                   if isinstance(n, ast.If))
class Ifs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = ifs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'__name__': 1, 'inputs': 1, 'path': 4, 'raw': 2, 'root': 2, 'report': 2, 'paths': 1, 'args': 2, 'resolved': 4, 'candidate': 3, 'name': 3, 'parts': 1, 'found': 2, 'tail': 1, 'value': 9, 'REQUIRED_NAME_TAGS': 1, 'len': 2, 'text': 3, 'is_link_gravity': 1, 'NUMERIC_ARITY': 1, 'allowed': 1, 'POSITIVE_TAGS': 1, 'NON_NEGATIVE_TAGS': 1, 'any': 1, 'COLOR_TAGS': 1, 'lower': 1, 'kind': 1, 'element': 3, 'item': 1, 'model_name': 1, 'node': 1, 'ref': 3, 'attr': 2, 'strict_references': 1, 'matches': 1, 'match': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 67)
if __name__ == "__main__":
    unittest.main()
