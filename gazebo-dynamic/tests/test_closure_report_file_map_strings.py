"""closure_report.py string literal lengths vs FILE_MAP.md (#3021). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def strings():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(len(n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, str))
class Strings(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lengths = strings()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({925: 1, 10: 2, 59: 1, 8: 4, 1: 21, 4: 7, 3: 17, 9: 3, 65: 1, 6: 5, 15: 2, 2: 16, 7: 4, 16: 2, 11: 2, 24: 1, 13: 1, 25: 2, 30: 1, 23: 1, 21: 1, 38: 1, 0: 2, 5: 5, 17: 2, 22: 1, 32: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.lengths.values()), 107)
if __name__ == "__main__":
    unittest.main()
