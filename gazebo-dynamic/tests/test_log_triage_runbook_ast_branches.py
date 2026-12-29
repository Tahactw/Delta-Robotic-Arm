"""log_triage.py AST child-count distribution vs RUNBOOK.md (#3592). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.child_counts, Counter({36: 1, 1: 1061, 3: 254, 2: 525, 20: 2, 8: 5, 5: 9, 14: 1, 27: 2, 10: 4, 6: 9, 7: 2, 0: 1572, 4: 49, 13: 3, 12: 2, 15: 1, 18: 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_branching_total(self):
        self.assertEqual(self.branching, 870)
if __name__ == "__main__":
    unittest.main()
