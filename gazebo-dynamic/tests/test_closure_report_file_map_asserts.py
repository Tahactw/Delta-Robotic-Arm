"""closure_report.py assert root names vs FILE_MAP.md (#1672). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def root(e):
    while isinstance(e, (ast.Subscript, ast.Attribute, ast.Call)):
        e = e.value if isinstance(e, (ast.Subscript, ast.Attribute)) else e.func
    return e.id if isinstance(e, ast.Name) else ast.unparse(e)
def assert_roots():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Assert):
            t = n.test
            left = t.left if isinstance(t, ast.Compare) else t
            out.append(root(left))
    return Counter(out)
class AssertRoots(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = assert_roots()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'stats': 2, 'abs': 3, 'seed_label': 2}))
    def test_absent_from_doc(self):
        for name in ('seed_label', 'closure_report'):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 7)
if __name__ == "__main__":
    unittest.main()
