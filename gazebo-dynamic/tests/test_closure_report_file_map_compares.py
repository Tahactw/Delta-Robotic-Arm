"""closure_report.py comparison operand roots vs FILE_MAP.md (#1969). Static AST/text only."""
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
def compares():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Compare):
            for o in n.ops:
                ops[type(o).__name__] += 1
            roots[root(n.left)] += 1
            for c in n.comparators:
                roots[root(c)] += 1
    return roots, ops
class Compares(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = compares()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'__name__': 1, "'__main__'": 1, 'len': 1, '1': 1, 'low': 1, 'high': 1, 'worst': 1, 'fail_mm': 1, 'stats': 2, '5': 1, 'abs': 3, '1e-12': 3, '{1.0: 2, 3.0: 1}': 1, 'seed_label': 2, "'seed42'": 1, "'control_log.csv'": 1, 'digest': 1, 'seen': 1, 'reader': 2, 'None': 1, 'COLUMN': 1, 'v': 1, 't': 1}))
        self.assertEqual(self.ops, Counter({'Eq': 7, 'Gt': 2, 'Lt': 3, 'In': 1, 'Is': 1, 'NotIn': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 30)
if __name__ == "__main__":
    unittest.main()
