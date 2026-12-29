"""validate_world.py function subtree sizes vs RUNBOOK.md (#3623). Static AST."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class AstSubtrees(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        funcs = [x for x in ast.walk(tree) if isinstance(
            x, (ast.FunctionDef, ast.AsyncFunctionDef))]
        cls.sizes = {x.name: sum(1 for _ in ast.walk(x))
                      for x in funcs}
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_sizes_exact(self):
        self.assertEqual(self.sizes, {'discover_inputs': 260, 'element_path': 114, 'env_paths': 73, 'validate_file': 2332, 'render_text': 371, 'build_parser': 95, 'main': 251, 'valid': 20, 'add': 41, '__init__': 185, '_first_existing': 32, 'resolve_model_uri': 279, 'resolve_path': 122, 'resolve_plugin': 135, 'is_entity_definition': 119, 'context': 17, 'add_reference': 307})
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.sizes), 17)
if __name__ == "__main__":
    unittest.main()
