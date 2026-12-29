"""validate_world.py function line spans vs RUNBOOK.md (#3653). Static AST."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class AstSpans(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        funcs = [x for x in ast.walk(tree) if isinstance(
            x, (ast.FunctionDef, ast.AsyncFunctionDef))]
        cls.spans = {x.name: x.end_lineno - x.lineno + 1
                      for x in funcs}
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_spans_exact(self):
        self.assertEqual(self.spans, {'discover_inputs': 43, 'element_path': 11, 'env_paths': 7, 'validate_file': 287, 'render_text': 34, 'build_parser': 37, 'main': 37, 'valid': 2, 'add': 7, '__init__': 33, '_first_existing': 5, 'resolve_model_uri': 32, 'resolve_path': 11, 'resolve_plugin': 14, 'is_entity_definition': 20, 'context': 2, 'add_reference': 42})
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.spans), 17)
if __name__ == "__main__":
    unittest.main()
