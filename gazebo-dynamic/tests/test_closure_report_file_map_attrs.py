"""closure_report.py attribute access roots vs FILE_MAP.md (#2631). Static AST/text only."""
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
def attrs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Attribute))
class Attrs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = attrs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'args': 4, 'math': 2, 're': 1, 'hashlib': 1, 'digest': 2, 'digests': 1, 'os': 16, 'argparse': 1, 'parser': 5, 'sys': 3, 'csv': 1, 'glob': 1, 'reader': 3, 'COLUMN': 1, 'match': 1, 'values': 1, 'handle': 1, 'row': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 46)
if __name__ == "__main__":
    unittest.main()
