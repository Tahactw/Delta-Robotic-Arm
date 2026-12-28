"""log_triage.py string literal lengths vs RUNBOOK.md (#3019). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.lengths, Counter({2086: 1, 4: 18, 2: 23, 67: 1, 33: 1, 69: 1, 65: 1, 8: 5, 1: 37, 10: 11, 5: 15, 6: 10, 79: 1, 58: 1, 0: 4, 11: 8, 7: 10, 12: 6, 17: 5, 20: 4, 18: 3, 14: 8, 16: 8, 9: 4, 19: 2, 15: 4, 22: 2, 3: 11, 42: 1, 26: 4, 29: 3, 28: 2, 27: 1, 34: 2, 23: 2, 24: 2, 35: 1, 129: 1, 36: 1, 25: 1, 51: 1, 30: 2, 13: 2, 31: 1, 46: 1, 39: 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.lengths.values()), 234)
if __name__ == "__main__":
    unittest.main()
