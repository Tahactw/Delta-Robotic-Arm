"""log_triage.py function signature argument kinds/names vs RUNBOOK.md (#2869). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.names, Counter({'raw': 2, 'path': 3, 'column': 1, 'row_number': 1, 'flags': 1, 'triage': 3, 'thresholds': 4, 'results_dir': 1, 'seed': 2, 'results': 1, 'directory': 1, 'verified': 1, 'closure': 1, 'taus': 1, 'times': 1, 'frozen': 1, 'argv': 1, 'self': 2, 'name': 1, 'ok': 1, 'detail': 1, 'kwargs': 1}))
        self.assertEqual(self.kinds, Counter({'args': 26, 'kwonly': 5, 'kwarg': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.funcs, 15)
        self.assertEqual(sum(self.kinds.values()), 32)
if __name__ == "__main__":
    unittest.main()
