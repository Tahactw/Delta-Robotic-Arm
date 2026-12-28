"""validate_world.py attribute access roots vs RUNBOOK.md (#2630). Static AST/text only."""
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
def attrs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Attribute))
class Attrs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = attrs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'argparse': 2, 're': 4, 'Path': 19, 'report': 49, 'args': 6, 'ET': 10, 'current': 3, "'/'": 1, 'self': 23, 'world_path': 1, 'root': 10, 'lines': 11, "'\\n'": 1, 'parser': 6, 'build_parser': 1, 'candidate': 4, 'parts': 1, 'parents': 5, 'name': 4, 'os': 3, 'raw': 2, 'path': 9, 'candidates': 4, 'parent': 2, 'parent_tag': 1, 'element': 31, 'sibling_groups': 2, 'text': 2, 'value': 6, 'found': 1, 'script_dir': 1, 'item': 2, 'parsed': 1, 'names': 1, "'; '": 1, 'link': 5, 'joint': 1, 'node': 4, 'NONFINITE_RE': 2, 'values': 1, 'e': 9, 'limit': 2, 'math': 3, 'resolver': 3, "', '": 1, 'r': 3, 'sys': 1, 'json': 1, 'paths': 1, 'roots': 1, 'rest': 1, 'child': 5, 'ref': 11, 'SYSTEM_PLUGIN_RE': 1, 'parent_model': 1, 'lower_node': 2, 'upper_node': 2, "' or '": 1, 'match': 1, 'counts': 1, 'glob_module': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 295)
if __name__ == "__main__":
    unittest.main()
