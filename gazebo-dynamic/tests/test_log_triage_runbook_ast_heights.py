"""log_triage.py function subtree heights vs RUNBOOK.md (#3742). Static."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def _height(node):
    children = list(ast.iter_child_nodes(node))
    return 0 if not children else 1 + max(_height(c) for c in children)
class AstHeights(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        funcs = [x for x in ast.walk(tree) if isinstance(
            x, (ast.FunctionDef, ast.AsyncFunctionDef))]
        cls.heights = {x.name: _height(x) for x in funcs}
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_heights_exact(self):
        self.assertEqual(self.heights, {'_parse_finite': 8, '_runs': 8, 'triage_result_json': 11, 'triage_control_log': 12, 'classify': 6, 'triage_seed': 7, 'render_text': 10, '_write_fixture': 9, 'self_test': 12, 'parse_seeds': 8, 'main': 10, 'stale_rows': 6, 'validate': 8, 'check': 5, 'outcome': 5})
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.heights), 15)
if __name__ == "__main__":
    unittest.main()
