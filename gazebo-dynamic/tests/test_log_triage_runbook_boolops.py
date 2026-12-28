"""log_triage.py bool-op operand roots vs RUNBOOK.md (#1936). Static AST/text only."""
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
def boolops():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.BoolOp):
            ops[type(n.op).__name__] += 1
            for v in n.values:
                roots[root(v)] += 1
    return roots, ops
class BoolOps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = boolops()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'triage': 2, 'previous': 1, 'all': 1, 'value': 2, 'reader': 1, '[]': 1, 'warn_only': 2, 'missed': 3, 'breach': 3, 'burst': 3, 'isolated': 3, 'stale': 2, 'frozen': 2, 'isinstance': 1, 'entry': 1, 'c': 2, 'fieldnames': 1, "'none'": 1}))
        self.assertEqual(self.ops, Counter({'Or': 4, 'And': 10}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 32)
if __name__ == "__main__":
    unittest.main()
