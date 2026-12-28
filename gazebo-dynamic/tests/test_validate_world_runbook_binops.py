"""validate_world.py binop operand roots vs RUNBOOK.md (#1998). Static AST/text only."""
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
def binops():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.BinOp):
            ops[type(n.op).__name__] += 1
            roots[root(n.left)] += 1
            roots[root(n.right)] += 1
    return roots, ops
class BinOps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = binops()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'script_dir': 2, "'pickplace.sdf'": 3, 'Path': 11, 'link_names': 2, "{'world'}": 1, "'worlds'": 3, 'self': 2, "'plugin'": 1, 'path': 3, 'nested_link_names': 1, "'gazebo-dynamic'": 2, 'root': 16, 'model_name': 9, 'name': 1, "'models'": 4, "'pickplace'": 1, 'candidate': 2, "'model.config'": 1, "'model.sdf'": 1}))
        self.assertEqual(self.ops, Counter({'Div': 31, 'BitOr': 2}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 66)
if __name__ == "__main__":
    unittest.main()
