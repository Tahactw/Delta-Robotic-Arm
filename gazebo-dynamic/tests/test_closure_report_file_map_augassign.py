"""closure_report.py augmented-assignment ops/targets vs FILE_MAP.md (#2300). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def root(e):
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def augassigns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    targets, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.AugAssign):
            ops[type(n.op).__name__] += 1
            targets[root(n.target)] += 1
    return targets, ops
class AugAssigns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets, cls.ops = augassigns()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_targets_exact(self):
        self.assertEqual(self.targets, Counter({'header': 1, 'line': 1}))
        self.assertEqual(self.ops, Counter({'Add': 2}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.targets.values()), 2)
if __name__ == "__main__":
    unittest.main()
