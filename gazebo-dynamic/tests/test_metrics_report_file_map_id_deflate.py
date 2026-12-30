"""metrics_report.py identifier deflate profile vs FILE_MAP.md (#6924). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def deflate(i):
    n = len(i)
    if n <= 1: return 0.0
    return round(len(zlib.compress(i.encode(), 9)) * 8 / n, 3)
class IdDeflate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(deflate(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({13.818: 34, 14.4: 34, 15.111: 25, 12.267: 12, 13.333: 27, 29.333: 123, 24.0: 130, 11.2: 3, 17.143: 69, 12.571: 22, 20.8: 131, 16.0: 52, 18.667: 191, 11.765: 2, 11.556: 2, 11.048: 5, 10.56: 3, 12.923: 9, 12.0: 6, 40.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
