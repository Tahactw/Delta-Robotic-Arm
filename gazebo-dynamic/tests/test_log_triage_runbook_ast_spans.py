"""log_triage.py function line spans vs RUNBOOK.md (#3652). Static AST."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.spans, {'_parse_finite': 8, '_runs': 13, 'triage_result_json': 25, 'triage_control_log': 58, 'classify': 13, 'triage_seed': 5, 'render_text': 35, '_write_fixture': 19, 'self_test': 57, 'parse_seeds': 8, 'main': 53, 'stale_rows': 2, 'validate': 14, 'check': 2, 'outcome': 3})
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.spans), 15)
if __name__ == "__main__":
    unittest.main()
