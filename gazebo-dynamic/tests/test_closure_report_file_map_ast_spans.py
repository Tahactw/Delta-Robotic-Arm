"""closure_report.py function line spans vs FILE_MAP.md (#3654). Static AST."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.spans, {'percentile': 13, 'summarize': 10, 'seed_label': 3, 'read_closure': 16, 'file_digest': 6, 'report': 45, 'self_test': 12, 'default_paths': 4, 'main': 19})
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.spans), 9)
if __name__ == "__main__":
    unittest.main()
