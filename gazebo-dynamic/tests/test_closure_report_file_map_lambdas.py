"""closure_report.py lambda params vs FILE_MAP.md (#1757). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def lambda_params():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Lambda):
            a = n.args
            names = [x.arg for x in a.posonlyargs + a.args + a.kwonlyargs]
            if a.vararg: names.append("*" + a.vararg.arg)
            if a.kwarg: names.append("**" + a.kwarg.arg)
            out.append(tuple(names))
    return Counter(out)
class LambdaParams(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.params = lambda_params()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_params_exact(self):
        self.assertEqual(self.params, Counter({(): 1}))
    def test_absent_from_doc(self):
        for name in ('lambda', 'closure_report'):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.params.values()), 1)
if __name__ == "__main__":
    unittest.main()
