"""validate_world.py function signature argument kinds/names vs RUNBOOK.md (#2870). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def signatures():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    kinds, names, funcs = Counter(), Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            funcs += 1
            a = n.args
            for x in a.posonlyargs:
                kinds["posonly"] += 1
                names[x.arg] += 1
            for x in a.args:
                kinds["args"] += 1
                names[x.arg] += 1
            if a.vararg:
                kinds["vararg"] += 1
                names[a.vararg.arg] += 1
            for x in a.kwonlyargs:
                kinds["kwonly"] += 1
                names[x.arg] += 1
            if a.kwarg:
                kinds["kwarg"] += 1
                names[a.kwarg.arg] += 1
    return names, kinds, funcs
class Signatures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.names, cls.kinds, cls.funcs = signatures()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_names_exact(self):
        self.assertEqual(self.names, Counter({'inputs': 1, 'element': 4, 'parents': 1, 'names': 1, 'path': 2, 'model_paths': 2, 'plugin_paths': 2, 'strict_references': 1, 'reports': 1, 'argv': 1, 'self': 6, 'world_path': 1, 'candidates': 1, 'value': 4, 'kind': 1}))
        self.assertEqual(self.kinds, Counter({'args': 28, 'vararg': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.funcs, 17)
        self.assertEqual(sum(self.kinds.values()), 29)
if __name__ == "__main__":
    unittest.main()
