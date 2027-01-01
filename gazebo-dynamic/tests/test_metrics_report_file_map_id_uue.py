"""metrics_report.py identifier uue profile vs FILE_MAP.md (#7884). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def uue(i):
    n = len(i)
    if n <= 1: return 0.0
    return round(((n + 2) // 3 * 4 + 2) * 8 / n, 3)
class IdUue(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(uue(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({13.091: 34, 14.4: 34, 12.444: 25, 11.733: 12, 12.0: 30, 16.0: 323, 20.0: 130, 12.571: 22, 14.0: 52, 13.333: 191, 12.235: 2, 11.556: 2, 11.429: 5, 12.16: 3, 13.538: 9, 13.0: 6, 24.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
