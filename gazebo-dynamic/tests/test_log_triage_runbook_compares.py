"""log_triage.py comparison operand roots vs RUNBOOK.md (#1967). Static AST/text only."""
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
        self.assertEqual(self.roots, Counter({'__name__': 1, "'__main__'": 1, 'self': 3, '1': 5, 'v': 2, 'thresholds': 5, 'triage': 1, 'taus': 1, 'None': 5, 'times': 1, 'previous': 1, 'd': 3, '0': 4, 'r': 3, 'clean': 1, '[]': 3, 'main': 5, '2': 7, 'value': 1, 'i': 1, 'verified': 1, 'warn_only': 2, '20': 1, 'missed': 3, "['missed_pick']": 1, 'breach': 3, "['closure_breach']": 1, '3': 1, 'burst': 3, "['saturation_burst']": 1, '6': 1, 'isolated': 3, 'stale': 2, "['stale_rows']": 1, "'stale_rows'": 1, 'frozen': 2, '19': 1, 'c': 4, 'fieldnames': 1, 'abs': 1, 'gap_limit': 1, 'entry': 1, 'True': 1, 'row': 1}))
        self.assertEqual(self.ops, Counter({'Eq': 25, 'Gt': 6, 'Lt': 2, 'IsNot': 4, 'Is': 2, 'LtE': 2, 'GtE': 2, 'In': 2, 'NotIn': 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 92)
if __name__ == "__main__":
    unittest.main()
