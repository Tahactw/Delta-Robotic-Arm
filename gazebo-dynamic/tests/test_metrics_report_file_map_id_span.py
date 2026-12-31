"""metrics_report.py identifier span profile vs FILE_MAP.md (#5244). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def span(i):
    return max(map(ord, i)) - min(map(ord, i))
class IdSpan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(span(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({33: 7, 34: 7, 46: 6, 20: 27, 21: 49, 25: 10, 23: 21, 27: 4, 22: 98, 19: 99, 14: 40, 13: 26, 30: 5, 26: 7, 28: 2, 3: 7, 2: 23, 52: 3, 11: 47, 18: 91, 6: 6, 15: 139, 8: 30, 24: 32, 37: 18, 12: 10, 17: 16, 36: 13, 16: 25, 9: 8, 48: 4, 45: 3, 0: 51, 43: 1, 5: 1, 65: 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
