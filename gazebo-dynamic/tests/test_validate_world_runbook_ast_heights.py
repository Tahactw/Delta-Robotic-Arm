"""validate_world.py function subtree heights vs RUNBOOK.md (#3743). Static."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def _height(node):
    children = list(ast.iter_child_nodes(node))
    return 0 if not children else 1 + max(_height(c) for c in children)
class AstHeights(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        funcs = [x for x in ast.walk(tree) if isinstance(
            x, (ast.FunctionDef, ast.AsyncFunctionDef))]
        cls.heights = {x.name: _height(x) for x in funcs}
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_heights_exact(self):
        self.assertEqual(self.heights, {'discover_inputs': 13, 'element_path': 7, 'env_paths': 12, 'validate_file': 12, 'render_text': 12, 'build_parser': 5, 'main': 11, 'valid': 6, 'add': 7, '__init__': 10, '_first_existing': 6, 'resolve_model_uri': 10, 'resolve_path': 7, 'resolve_plugin': 8, 'is_entity_definition': 7, 'context': 5, 'add_reference': 8})
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.heights), 17)
if __name__ == "__main__":
    unittest.main()
