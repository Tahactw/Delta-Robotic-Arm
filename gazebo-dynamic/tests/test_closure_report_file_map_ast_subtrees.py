"""closure_report.py function subtree sizes vs FILE_MAP.md (#3624). Static AST."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.sizes, {'percentile': 135, 'summarize': 77, 'seed_label': 47, 'read_closure': 132, 'file_digest': 54, 'report': 415, 'self_test': 121, 'default_paths': 53, 'main': 156})
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_count(self):
        self.assertEqual(len(self.sizes), 9)
if __name__ == "__main__":
    unittest.main()
