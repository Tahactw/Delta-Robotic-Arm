"""log_triage.py AST depth distribution vs RUNBOOK.md (#3502). Static AST/text."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.depths, Counter({0: 1, 1: 36, 2: 187, 3: 388, 4: 559, 5: 629, 6: 595, 7: 474, 8: 319, 9: 171, 10: 82, 11: 39, 12: 19, 13: 4}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_max_and_total(self):
        self.assertEqual(max(self.depths), 13)
        self.assertEqual(sum(self.depths.values()), 3503)
if __name__ == "__main__":
    unittest.main()
