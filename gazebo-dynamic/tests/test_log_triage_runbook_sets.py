"""log_triage.py set literal sizes/element roots vs RUNBOOK.md (#2779). Static AST/text only."""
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
def sets():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sizes, roots = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Set):
            sizes[len(n.elts)] += 1
            for e in n.elts:
                roots[root(e)] += 1
    return roots, sizes
class Sets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.sizes = sets()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({}))
        self.assertEqual(self.sizes, Counter({}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.sizes.values()), 0)
if __name__ == "__main__":
    unittest.main()
