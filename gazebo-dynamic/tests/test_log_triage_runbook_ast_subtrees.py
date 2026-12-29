"""log_triage.py function subtree sizes vs RUNBOOK.md (#3622). Static AST."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class AstSubtrees(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        funcs = [x for x in ast.walk(tree) if isinstance(
            x, (ast.FunctionDef, ast.AsyncFunctionDef))]
        cls.sizes = {x.name: sum(1 for _ in ast.walk(x))
                      for x in funcs}
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_sizes_exact(self):
        self.assertEqual(self.sizes, {'_parse_finite': 94, '_runs': 74, 'triage_result_json': 269, 'triage_control_log': 628, 'classify': 93, 'triage_seed': 64, 'render_text': 354, '_write_fixture': 292, 'self_test': 740, 'parse_seeds': 61, 'main': 406, 'stale_rows': 24, 'validate': 112, 'check': 27, 'outcome': 23})
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.sizes), 15)
if __name__ == "__main__":
    unittest.main()
