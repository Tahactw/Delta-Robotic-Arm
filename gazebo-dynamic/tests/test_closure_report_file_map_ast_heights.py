"""closure_report.py function subtree heights vs FILE_MAP.md (#3744). Static."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.heights, {'percentile': 7, 'summarize': 9, 'seed_label': 8, 'read_closure': 10, 'file_digest': 8, 'report': 11, 'self_test': 7, 'default_paths': 7, 'main': 8})
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.heights), 9)
if __name__ == "__main__":
    unittest.main()
