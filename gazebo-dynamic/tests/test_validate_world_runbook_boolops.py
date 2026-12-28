"""validate_world.py bool-op operand roots vs RUNBOOK.md (#1937). Static AST/text only."""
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
def boolops():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.BoolOp):
            ops[type(n.op).__name__] += 1
            for v in n.values:
                roots[root(v)] += 1
    return roots, ops
class BoolOps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = boolops()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'root': 2, 'args': 1, 'any': 5, 'self': 2, 'value': 6, 'REQUIRED_NAME_TAGS': 1, 'is_entity_definition': 7, 'name': 7, 'SCOPED_NAME_TAGS': 1, 'text': 4, 'element': 10, 'parent': 2, 'BOOLEAN_TAGS': 1, 'is_link_gravity': 1, 'allowed': 2, 'POSITIVE_TAGS': 1, 'NON_NEGATIVE_TAGS': 1, 'COLOR_TAGS': 1, 'lower': 3, 'upper': 2, 'e': 5, 'node': 4, 'ref': 1, 'leaf': 1, 'link': 2, "''": 8, 'candidate': 2, 'child': 2, 'v': 2, 'report': 1, "'n/a'": 1, 'lower_node': 1, 'upper_node': 1}))
        self.assertEqual(self.ops, Counter({'And': 27, 'Or': 15}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 91)
if __name__ == "__main__":
    unittest.main()
