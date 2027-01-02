"""metrics_report.py identifier cpio profile vs FILE_MAP.md (#7494). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def cpio(i):
    n = len(i)
    if n <= 1: return 0.0
    total = 110 + len("id.txt") + 1 + n
    total = (total + 3) // 4 * 4 + 110 + len("TRAILER!!!") + 1
    total = (total + 511) // 512 * 512
    return round(total * 8 / n, 3)
class IdCpio(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(cpio(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({372.364: 34, 409.6: 34, 455.111: 25, 273.067: 12, 341.333: 27, 1365.333: 123, 1024.0: 130, 204.8: 3, 585.143: 69, 292.571: 22, 819.2: 131, 512.0: 52, 682.667: 191, 240.941: 2, 227.556: 2, 195.048: 5, 163.84: 3, 315.077: 9, 256.0: 6, 2048.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
