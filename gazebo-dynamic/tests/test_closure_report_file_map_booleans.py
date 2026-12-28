"""closure_report.py boolean literal values vs FILE_MAP.md (#3081). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def booleans():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(repr(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, bool))
class Booleans(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.values = booleans()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_values_exact(self):
        self.assertEqual(self.values, Counter({}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.values.values()), 0)
if __name__ == "__main__":
    unittest.main()
