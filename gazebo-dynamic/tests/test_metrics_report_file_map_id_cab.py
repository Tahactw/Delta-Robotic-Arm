"""metrics_report.py identifier cab profile vs FILE_MAP.md (#7584). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def cab(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((36 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdCab(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(cab(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({40.0: 34, 43.2: 34, 47.111: 25, 31.467: 12, 37.333: 27, 125.333: 123, 96.0: 130, 25.6: 3, 58.286: 69, 33.143: 22, 78.4: 131, 52.0: 52, 66.667: 191, 28.706: 2, 27.556: 2, 24.762: 5, 22.08: 3, 35.077: 9, 30.0: 6, 184.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
