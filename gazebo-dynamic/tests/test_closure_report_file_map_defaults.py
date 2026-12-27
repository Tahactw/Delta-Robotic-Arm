"""closure_report.py default-arg params vs FILE_MAP.md (#1787). Static AST/text only."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def defaults():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = {}
    for n in ast.walk(tree):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            a = n.args
            pos = a.posonlyargs + a.args
            d = {}
            for arg, dv in zip(pos[len(pos)-len(a.defaults):],
                               a.defaults):
                d[arg.arg] = ast.unparse(dv)
            for arg, dv in zip(a.kwonlyargs, a.kw_defaults):
                if dv is not None:
                    d[arg.arg] = ast.unparse(dv)
            if d:
                out[n.name] = d
    return out
class Defaults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defaults = defaults()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_defaults_exact(self):
        self.assertEqual(self.defaults, {'main': {'argv': 'None'}})
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(
            sum(len(v) for v in self.defaults.values()), 1)
if __name__ == "__main__":
    unittest.main()
