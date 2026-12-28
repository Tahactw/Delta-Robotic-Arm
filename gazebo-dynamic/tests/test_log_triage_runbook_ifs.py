"""log_triage.py if statement test roots vs RUNBOOK.md (#2509). Static AST/text only."""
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
    return ast.unparse(e)
def ifs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.test) for n in ast.walk(tree)
                   if isinstance(n, ast.If))
class Ifs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = ifs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'__name__': 1, 'value': 2, 'current': 2, 'path': 2, 'isinstance': 4, 'rows': 1, 'positive': 1, 'triage': 4, 'seeds': 1, 'args': 3, 'self': 2, 'flag': 1, 'previous': 1, 'missing': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 26)
if __name__ == "__main__":
    unittest.main()
