"""closure_report.py tuple literal sizes/element roots vs FILE_MAP.md (#2691). Static AST/text only."""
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
def tuples():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sizes, roots = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Tuple):
            sizes[len(n.elts)] += 1
            for e in n.elts:
                roots[root(e)] += 1
    return roots, sizes
class Tuples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.sizes = tuples()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'path': 1, 'digest': 1, 'str': 4, 'OSError': 1, 'ValueError': 1}))
        self.assertEqual(self.sizes, Counter({2: 4}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.sizes.values()), 4)
if __name__ == "__main__":
    unittest.main()
