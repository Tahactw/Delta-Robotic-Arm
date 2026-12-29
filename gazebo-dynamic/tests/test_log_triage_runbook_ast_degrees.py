"""log_triage.py AST node total-degree vs RUNBOOK.md (#3772). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class AstDegrees(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.degrees = Counter(
            len(list(ast.iter_child_nodes(x))) + (0 if x is tree else 1)
            for x in ast.walk(tree))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_degrees_exact(self):
        self.assertEqual(self.degrees, Counter({36: 1, 2: 1061, 4: 254, 3: 525, 21: 2, 9: 5, 6: 9, 15: 1, 28: 2, 11: 4, 7: 9, 8: 2, 1: 1572, 5: 49, 14: 3, 13: 2, 16: 1, 19: 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.degrees.values()), 3503)
        self.assertEqual(max(self.degrees), 36)
if __name__ == "__main__":
    unittest.main()
