"""metrics_report.py identifier mcintosh profile vs FILE_MAP.md (#5604). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def mcintosh(i):
    c = Counter(i); n = len(i); S = len(c)
    if n <= 1: return 0.0
    return round((n - math.sqrt(sum(v * v for v in c.values()))) / (n - n / math.sqrt(S)), 3)
class IdMcintosh(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(mcintosh(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.971: 7, 0.983: 17, 0.98: 26, 0.926: 2, 0.977: 10, 0.982: 2, 0.97: 2, 0.99: 2, 0.933: 3, 1.0: 495, 0.938: 2, 0.985: 8, 0.969: 3, 0.964: 11, 0.877: 5, 0.975: 14, 0.916: 3, 0.869: 10, 0.973: 8, 0.952: 2, 0.972: 35, 0.966: 39, 0.948: 2, 0.917: 12, 0.976: 6, 0.974: 5, 0.959: 3, 0.947: 5, 0.968: 4, 0.956: 119, 0.951: 3, 0.958: 2, 0.798: 2, 0.928: 3, 0.0: 51, 0.965: 1, 0.9: 5, 0.946: 8}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
