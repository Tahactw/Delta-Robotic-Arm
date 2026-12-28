"""closure_report.py plain-assignment target roots vs FILE_MAP.md (#2961). Static AST/text only."""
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
    return type(e).__name__
def assigns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, total = Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.Assign):
            total += 1
            for t in n.targets:
                roots[root(t)] += 1
    return roots, total
class Assigns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.total = assigns()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'COLUMN': 1, 'ordered': 1, 'rank': 1, 'low': 1, 'high': 1, 'match': 1, 'digest': 1, 'thresholds': 1, 'header': 1, 'worst': 2, 'values': 3, 'stats': 2, 'here': 1, 'pattern': 1, 'parser': 1, 'args': 1, 'paths': 1, 'reader': 1, 'line': 1, 'digests': 1, 'raw': 1, 'count': 1, 'seen': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 27)
if __name__ == "__main__":
    unittest.main()
