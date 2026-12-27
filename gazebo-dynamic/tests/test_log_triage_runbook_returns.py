"""log_triage.py return value roots vs RUNBOOK.md (#2238). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.roots, Counter({'value': 1, 'lengths': 1, 'triage': 1, 'classify': 1, 'lines': 1, 'failed': 1, 'seeds': 1, 'any': 1, 'self': 1, 'None': 1, 'self_test': 1, 'triage_seed': 1, '2': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 13)
if __name__ == "__main__":
    unittest.main()
