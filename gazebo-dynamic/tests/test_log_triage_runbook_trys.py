"""log_triage.py try statement handler roots vs RUNBOOK.md (#2569). Static AST/text only."""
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
def trys():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, tries, finals = Counter(), 0, 0
    for n in ast.walk(tree):
        if isinstance(n, (ast.Try, ast.TryStar)):
            tries += 1
            if n.finalbody:
                finals += 1
            for h in n.handlers:
                roots[root(h.type) if h.type else "bare"] += 1
    return roots, tries, finals
class Trys(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.tries, cls.finals = trys()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'TypeError': 1, 'OSError': 2, 'ValueError': 1, 'DataError': 1}))
        self.assertEqual((self.tries, self.finals), (5, 0))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 5)
if __name__ == "__main__":
    unittest.main()
