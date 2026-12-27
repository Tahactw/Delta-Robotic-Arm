"""closure_report.py return value roots vs FILE_MAP.md (#2240). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def root(e):
    if e is None:
        return "None"
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def returns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Return))
class Returns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = returns()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'ordered': 3, 'len': 1, 'match': 1, 'values': 1, 'digest': 1, '0': 2, 'sorted': 1, '1': 1, 'self_test': 1, '2': 2, 'report': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 15)
if __name__ == "__main__":
    unittest.main()
