"""log_triage.py generator-expression element roots vs RUNBOOK.md (#2929). Static AST/text only."""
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
def genexps():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, gens, ifs = Counter(), 0, 0
    for n in ast.walk(tree):
        if isinstance(n, ast.GeneratorExp):
            gens += 1
            roots[root(n.elt)] += 1
            ifs += sum(len(g.ifs) for g in n.generators)
    return roots, gens, ifs
class GenExps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.gens, cls.ifs = genexps()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'Constant': 5, 'i': 3, 'r': 1, 'abs': 1, 'c': 1}))
        self.assertEqual(self.ifs, 5)
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.gens, 11)
if __name__ == "__main__":
    unittest.main()
