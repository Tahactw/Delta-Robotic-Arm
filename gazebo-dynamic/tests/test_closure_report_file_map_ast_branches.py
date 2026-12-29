"""closure_report.py AST child-count distribution vs FILE_MAP.md (#3594). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class AstBranches(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.child_counts = Counter(
            len(list(ast.iter_child_nodes(x))) for x in ast.walk(tree))
        cls.branching = sum(v for k, v in cls.child_counts.items()
                            if k > 1)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_child_counts_exact(self):
        self.assertEqual(self.child_counts, Counter({21: 1, 1: 384, 2: 168, 11: 3, 3: 97, 4: 10, 5: 9, 16: 1, 13: 1, 12: 1, 0: 550, 9: 1, 10: 1, 6: 2, 7: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_branching_total(self):
        self.assertEqual(self.branching, 296)
if __name__ == "__main__":
    unittest.main()
