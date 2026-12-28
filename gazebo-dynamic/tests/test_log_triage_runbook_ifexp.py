"""log_triage.py conditional branch roots vs RUNBOOK.md (#2058). Static AST/text only."""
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
def ifexp():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, count = Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.IfExp):
            count += 1
            roots[root(n.body)] += 1
            roots[root(n.orelse)] += 1
    return roots, count
class IfExp(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.count = ifexp()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'max': 1, '0': 3, 'taus': 1, 'len': 1, 'times': 1, 'tuple': 1, '1': 2, "'n/a'": 1, 'str': 1, "'CLEAN'": 1, 'r': 2, "'RESULT: CLEAN (no anomaly class triggered)'": 1, 'map': 1, '0.0': 1, 'i': 1, 'beside_script': 1, 'Path': 1, "'clean'": 1, "'anomaly'": 1, "''": 2, 'detail': 1, "'PASS'": 1, "'FAIL'": 1}))
        self.assertEqual(self.count, 14)
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 28)
if __name__ == "__main__":
    unittest.main()
