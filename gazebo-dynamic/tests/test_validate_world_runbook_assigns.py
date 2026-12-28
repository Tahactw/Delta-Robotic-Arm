"""validate_world.py plain-assignment target roots vs RUNBOOK.md (#2960). Static AST/text only."""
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
def assigns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, total = Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.Assign):
            total += 1
            for t in n.targets:
                roots[root(t)] += 1
    return roots, total
class Assigns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.total = assigns()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'SCOPED_NAME_TAGS': 1, 'REQUIRED_NAME_TAGS': 1, 'BOOLEAN_TAGS': 1, 'POSITIVE_TAGS': 1, 'NON_NEGATIVE_TAGS': 1, 'COLOR_TAGS': 1, 'NONFINITE_RE': 1, 'SYSTEM_PLUGIN_RE': 1, 'script_dir': 1, 'candidates': 2, 'report': 10, 'error': 1, 'warn': 1, 'elements': 1, 'resolver': 1, 'valid': 1, 'parser': 1, 'args': 1, 'paths': 1, 'reports': 1, 'deficient': 2, 'label': 1, 'name': 2, 'current': 1, 'self': 3, 'rest': 1, 'parts': 1, 'model_name': 1, 'found': 2, 'raw': 3, 'path': 3, 'names': 1, 'root': 1, 'parent': 3, 'parent_tag': 1, 'parent_model': 1, 'link_names': 1, 'nested_link_names': 1, 'known': 1, 'text': 1, 'is_link_gravity': 1, 'tokens': 1, 'allowed': 1, 'lower_node': 1, 'value': 3, 'ctx': 1, 'status': 1, 'payload': 1, 'resolved': 7, 'parsed': 1, 'line': 1, 'where': 1, 'parents': 1, 'scopes': 1, 'node': 1, 'ref': 1, 'leaf': 1, 'lower': 1, 'upper': 1, 'counts': 1, 'summary': 1, 'message': 1, 'matches': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 93)
if __name__ == "__main__":
    unittest.main()
