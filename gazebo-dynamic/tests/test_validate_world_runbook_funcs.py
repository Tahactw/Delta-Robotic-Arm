"""validate_world.py function definition kinds/names vs RUNBOOK.md (#2600). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def funcs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    names, kinds = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            kinds[type(n).__name__] += 1
            names[n.name] += 1
    return names, kinds
class Funcs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.names, cls.kinds = funcs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_names_exact(self):
        self.assertEqual(self.names, Counter({'discover_inputs': 1, 'element_path': 1, 'env_paths': 1, 'validate_file': 1, 'render_text': 1, 'build_parser': 1, 'main': 1, 'valid': 1, 'add': 1, '__init__': 1, '_first_existing': 1, 'resolve_model_uri': 1, 'resolve_path': 1, 'resolve_plugin': 1, 'is_entity_definition': 1, 'context': 1, 'add_reference': 1}))
        self.assertEqual(self.kinds, Counter({'FunctionDef': 17}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.names.values()), 17)
if __name__ == "__main__":
    unittest.main()
