"""log_triage.py with-statement calls vs RUNBOOK.md (#1640). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def with_calls():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, (ast.With, ast.AsyncWith)):
            for item in n.items:
                e = item.context_expr
                out.append(ast.unparse(e.func) if isinstance(e, ast.Call) else ast.unparse(e))
    return Counter(out)
class WithCalls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.calls = with_calls()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_calls_exact(self):
        self.assertEqual(self.calls, Counter({'path.open': 1, 'tempfile.TemporaryDirectory': 1}))
    def test_absent_from_doc(self):
        for name in ('TemporaryDirectory', 'log_triage'):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.calls.values()), 2)
if __name__ == "__main__":
    unittest.main()
