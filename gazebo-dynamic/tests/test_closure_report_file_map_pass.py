"""closure_report.py pass statement count vs FILE_MAP.md (#2361). Static AST/text only."""
import ast, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def passes():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return sum(1 for n in ast.walk(tree) if isinstance(n, ast.Pass))
class Passes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.count = passes()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_count_exact(self):
        self.assertEqual(self.count, 0)
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_nonnegative(self):
        self.assertGreaterEqual(self.count, 0)
if __name__ == "__main__":
    unittest.main()
