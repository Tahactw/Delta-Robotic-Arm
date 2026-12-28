"""validate_world.py comparison operand roots vs RUNBOOK.md (#1968). Static AST/text only."""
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
def compares():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Compare):
            for o in n.ops:
                ops[type(o).__name__] += 1
            roots[root(n.left)] += 1
            for c in n.comparators:
                roots[root(c)] += 1
    return roots, ops
class Compares(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = compares()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'__name__': 1, "'__main__'": 1, 'current': 1, 'None': 20, "b'<!ENTITY'": 1, 'raw': 1, 'root': 4, "'sdf'": 2, 'resolved': 4, 'found': 3, 'len': 2, '1': 2, 'element': 13, 'NUMERIC_ARITY': 1, 'kind': 1, "'plugin'": 3, "'uri'": 1, 'roots': 1, 'model_name': 1, "'/'": 3, 'value': 3, 'parent': 3, 'REQUIRED_NAME_TAGS': 1, 'name': 1, 'SCOPED_NAME_TAGS': 1, 'parent_model': 2, 'attr': 2, "'version'": 1, "'gravity'": 1, "'link'": 6, 'BOOLEAN_TAGS': 1, 'allowed': 2, 'POSITIVE_TAGS': 1, 'NON_NEGATIVE_TAGS': 1, "'size'": 1, 'COLOR_TAGS': 1, 'e': 7, "'limit'": 1, 'lower': 2, 'upper': 2, 'argv': 1, 'p': 1, "('', '.')": 1, 'line': 1, "'joint'": 2, 'node': 1, 'ref': 3, 'known': 2, 'leaf': 1, 'text': 1, "{'true', 'false', '0', '1'}": 1, 'lower_node': 1, 'upper_node': 1, "'filename'": 1, "'resolved'": 1, 'parent_tag': 10, "{'sdf', 'world', 'model'}": 1, "'model'": 3, "{'link', 'model'}": 1, "{'world', 'model', 'link'}": 2, "'world'": 1, "'sensor'": 1, 'link': 1, 'v': 5, '0': 4, "'external'": 1, 'child': 1}))
        self.assertEqual(self.ops, Counter({'Eq': 26, 'IsNot': 17, 'In': 14, 'NotEq': 2, 'NotIn': 9, 'Is': 3, 'Gt': 3, 'LtE': 2, 'Lt': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 156)
if __name__ == "__main__":
    unittest.main()
