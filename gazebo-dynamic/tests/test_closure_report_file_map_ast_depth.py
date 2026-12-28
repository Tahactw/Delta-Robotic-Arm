"""closure_report.py AST depth distribution vs FILE_MAP.md (#3504). Static AST/text."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.depths, Counter({0: 1, 1: 21, 2: 88, 3: 134, 4: 236, 5: 285, 6: 214, 7: 129, 8: 61, 9: 33, 10: 19, 11: 7, 12: 2}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_max_and_total(self):
        self.assertEqual(max(self.depths), 12)
        self.assertEqual(sum(self.depths.values()), 1230)
if __name__ == "__main__":
    unittest.main()
