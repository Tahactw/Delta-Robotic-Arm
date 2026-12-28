"""validate_world.py f-string roots vs RUNBOOK.md (#1876). Static AST/text only."""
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
def fstring_roots():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.FormattedValue))
class FStringRoots(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = fstring_roots()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'valid': 1, 'len': 4, 'name': 2, 'root': 1, 'status': 1, 'report': 10, 'exc': 2, 'line': 1, 'column': 1, 'where': 1, 'context': 17, 'tag': 1, 'scopes': 1, 'text': 7, 'str': 1, 'lower': 1, 'upper': 1, 'kind': 2, 'value': 6, 'ctx': 1, 'summary': 1, 'message': 2, 'role': 2, 'ref': 8, 'attr': 1, 'token': 2, 'k': 1, 'v': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 80)
if __name__ == "__main__":
    unittest.main()
