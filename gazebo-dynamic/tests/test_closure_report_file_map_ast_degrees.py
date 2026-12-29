"""closure_report.py AST node total-degree vs FILE_MAP.md (#3774). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class AstDegrees(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.degrees = Counter(
            len(list(ast.iter_child_nodes(x))) + (0 if x is tree else 1)
            for x in ast.walk(tree))
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_degrees_exact(self):
        self.assertEqual(self.degrees, Counter({21: 1, 2: 384, 3: 168, 12: 3, 4: 97, 5: 10, 6: 9, 17: 1, 14: 1, 13: 1, 1: 550, 10: 1, 11: 1, 7: 2, 8: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total_max(self):
        self.assertEqual(sum(self.degrees.values()), 1230)
        self.assertEqual(max(self.degrees), 21)
if __name__ == "__main__":
    unittest.main()
