"""closure_report.py conditional branch roots vs FILE_MAP.md (#2060). Static AST/text only."""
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
def ifexp():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, count = Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.IfExp):
            count += 1
            roots[root(n.body)] += 1
            roots[root(n.orelse)] += 1
    return roots, count
class IfExp(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.count = ifexp()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'match': 1, 'path': 1}))
        self.assertEqual(self.count, 1)
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 2)
if __name__ == "__main__":
    unittest.main()
