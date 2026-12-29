"""validate_world.py AST depth distribution vs RUNBOOK.md (#3503). Static AST/text."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class AstDepth(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.depths, stack = Counter(), [(tree, 0)]
        while stack:
            node, d = stack.pop()
            cls.depths[d] += 1
            for child in ast.iter_child_nodes(node):
                stack.append((child, d + 1))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_depths_exact(self):
        self.assertEqual(self.depths, Counter({0: 1, 1: 35, 2: 152, 3: 496, 4: 639, 5: 710, 6: 752, 7: 721, 8: 539, 9: 372, 10: 200, 11: 84, 12: 40, 13: 10, 14: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_max_and_total(self):
        self.assertEqual(max(self.depths), 14)
        self.assertEqual(sum(self.depths.values()), 4752)
if __name__ == "__main__":
    unittest.main()
