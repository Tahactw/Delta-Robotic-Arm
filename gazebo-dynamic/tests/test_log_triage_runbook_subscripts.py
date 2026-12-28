"""log_triage.py subscript index roots vs RUNBOOK.md (#1905). Static AST/text only."""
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
def subscript_roots():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.slice) for n in ast.walk(tree)
                   if isinstance(n, ast.Subscript))
class SubscriptRoots(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = subscript_roots()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'int': 7, 'float': 6, 'str': 4, 'bool': 2, 'dict': 1, 'tuple': 1, "'cubes'": 1, "'sorted'": 1, "'verified'": 1, 'SeedTriage': 1, 'Sequence': 3, '0': 1, "'stale_rows'": 1, "'verdict'": 1, '1:': 1, '1': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 33)
if __name__ == "__main__":
    unittest.main()
