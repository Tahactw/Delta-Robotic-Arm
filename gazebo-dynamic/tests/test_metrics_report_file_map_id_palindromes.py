"""metrics_report.py identifier-palindrome distribution vs FILE_MAP.md (#4284). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
class IdPalindromes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter((i == i[::-1], len(i)) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({(False, 11): 34, (False, 10): 34, (False, 9): 25, (False, 15): 12, (False, 12): 27, (False, 3): 120, (False, 4): 130, (False, 20): 3, (False, 7): 69, (False, 14): 22, (False, 5): 126, (False, 8): 52, (False, 6): 191, (False, 17): 2, (False, 18): 2, (False, 21): 5, (False, 25): 3, (False, 13): 9, (False, 16): 6, (False, 2): 6, (True, 1): 51, (True, 5): 5, (True, 3): 3}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
