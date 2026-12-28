"""closure_report.py None literal count vs FILE_MAP.md (#3111). Static AST/text only."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class Nones(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.total = sum(1 for x in ast.walk(tree)
                        if isinstance(x, ast.Constant) and x.value is None)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_total_exact(self):
        self.assertEqual(self.total, 3)
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_nonnegative(self):
        self.assertGreaterEqual(self.total, 0)
if __name__ == "__main__":
    unittest.main()
