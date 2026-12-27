"""log_triage.py default-arg params vs RUNBOOK.md (#1785). Static AST/text only."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.defaults, {'_write_fixture': {'seed': '7', 'verified': '6', 'closure': '(0.2,) * 20', 'taus': 'None', 'times': 'None', 'frozen': 'False'}, 'main': {'argv': 'None'}, 'check': {'detail': "''"}})
    def test_absent_from_doc(self):
        for name in ('_write_fixture', 'log_triage'):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(
            sum(len(v) for v in self.defaults.values()), 8)
if __name__ == "__main__":
    unittest.main()
