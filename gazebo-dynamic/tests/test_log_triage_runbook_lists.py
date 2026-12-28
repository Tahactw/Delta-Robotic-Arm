"""log_triage.py list literal sizes/element roots vs RUNBOOK.md (#2719). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def root(e):
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return type(e).__name__
def lists():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sizes, roots = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.List):
            sizes[len(n.elts)] += 1
            for e in n.elts:
                roots[root(e)] += 1
    return roots, sizes
class Lists(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.sizes = lists()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'Constant': 16, 'thresholds': 1, 'JoinedStr': 1, 'str': 5}))
        self.assertEqual(self.sizes, Counter({0: 11, 3: 6, 1: 5}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.sizes.values()), 22)
if __name__ == "__main__":
    unittest.main()
