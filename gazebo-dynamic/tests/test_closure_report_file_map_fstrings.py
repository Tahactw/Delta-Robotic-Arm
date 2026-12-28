"""closure_report.py f-string roots vs FILE_MAP.md (#1877). Static AST/text only."""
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
def fstring_roots():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.FormattedValue))
class FStringRoots(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = fstring_roots()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({"'file'": 1, "'seed'": 1, "'n'": 1, "'mean_mm'": 1, "'p95_mm'": 1, "'max_mm'": 1, 'match': 1, 'COLUMN': 3, 'thresholds': 1, 'fail_mm': 3, 'format': 1, 'path': 4, 'seed_label': 1, 'stats': 4, 'worst': 2, 'count': 2, 'reader': 1, 'seen': 1, 'exc': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 31)
if __name__ == "__main__":
    unittest.main()
