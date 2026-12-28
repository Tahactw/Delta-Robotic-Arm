"""validate_world.py for-loop kinds/target roots vs RUNBOOK.md (#2480). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def root(e):
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def forloops():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    targets, kinds = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, (ast.For, ast.AsyncFor)):
            kinds[type(n).__name__] += 1
            targets[root(n.target)] += 1
    return targets, kinds
class ForLoops(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets, cls.kinds = forloops()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_targets_exact(self):
        self.assertEqual(self.targets, Counter({'candidate': 3, 'name': 2, 'parent': 1, 'element': 3, 'group': 1, 'joint': 1, 'limit': 1, 'report': 1, 'item': 2, 'root': 4, 'child': 1, 'role': 1, 'attr': 2, 'token': 1, 'message': 2, 'ref': 1, 'match': 2}))
        self.assertEqual(self.kinds, Counter({'For': 29}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.targets.values()), 29)
if __name__ == "__main__":
    unittest.main()
