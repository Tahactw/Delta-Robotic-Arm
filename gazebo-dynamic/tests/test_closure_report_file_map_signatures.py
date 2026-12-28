"""closure_report.py function signature argument kinds/names vs FILE_MAP.md (#2871). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.names, Counter({'values': 2, 'pct': 1, 'thresholds': 1, 'path': 3, 'paths': 1, 'warn_mm': 1, 'fail_mm': 1, 'argv': 1}))
        self.assertEqual(self.kinds, Counter({'args': 11}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.funcs, 9)
        self.assertEqual(sum(self.kinds.values()), 11)
if __name__ == "__main__":
    unittest.main()
