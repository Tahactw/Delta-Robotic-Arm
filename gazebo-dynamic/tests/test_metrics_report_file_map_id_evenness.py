"""metrics_report.py identifier evenness profile vs FILE_MAP.md (#5064). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def evenness(i):
    c = Counter(i); n = len(i); k = len(c)
    if k <= 1: return 1.0
    return round(-sum((v / n) * math.log(v / n) for v in c.values()) / math.log(k), 3)
class IdEvenness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(evenness(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.973: 9, 0.987: 11, 0.985: 23, 0.943: 2, 0.983: 10, 0.984: 2, 0.991: 2, 0.946: 15, 1.0: 546, 0.949: 5, 0.988: 8, 0.969: 3, 0.971: 9, 0.917: 5, 0.975: 6, 0.936: 3, 0.918: 10, 0.974: 17, 0.961: 2, 0.98: 20, 0.976: 39, 0.952: 2, 0.966: 2, 0.979: 12, 0.982: 9, 0.978: 6, 0.977: 11, 0.958: 11, 0.97: 120, 0.967: 2, 0.861: 2, 0.931: 5, 0.959: 3, 0.96: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
