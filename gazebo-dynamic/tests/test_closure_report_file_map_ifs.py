"""closure_report.py if statement test roots vs FILE_MAP.md (#2511). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def root(e):
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def ifs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.test) for n in ast.walk(tree)
                   if isinstance(n, ast.If))
class Ifs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = ifs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'__name__': 1, 'values': 2, 'len': 1, 'low': 1, 'worst': 1, 'args': 1, 'paths': 1, 'COLUMN': 1, 'digest': 1, 'raw': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 11)
if __name__ == "__main__":
    unittest.main()
