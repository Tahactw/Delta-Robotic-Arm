"""closure_report.py numeric literal values vs FILE_MAP.md (#2991). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def numerics():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(repr(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, (int, float))
                   and not isinstance(n.value, bool))
class Numerics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.values = numerics()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_values_exact(self):
        self.assertEqual(self.values, Counter({'0.0': 2, '0': 3, '1': 6, '0.5': 1, '1.0': 4, '2.0': 1, '4.0': 2, '5': 1, '1e-12': 3, '2': 3, '100.0': 2, '95': 1, '3.0': 3, '1.5': 1, '3.6': 1, '65536': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.values.values()), 35)
if __name__ == "__main__":
    unittest.main()
