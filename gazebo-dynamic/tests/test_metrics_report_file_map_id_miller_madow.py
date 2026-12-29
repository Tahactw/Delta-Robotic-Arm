"""metrics_report.py identifier miller_madow profile vs FILE_MAP.md (#5934). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def miller_madow(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    H = -sum((v / n) * math.log(v / n) for v in vals)
    return round(H + (S - 1) / (2 * n), 3)
class IdMillerMadow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(miller_madow(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.167: 7, 2.681: 11, 2.564: 25, 2.134: 2, 2.432: 10, 2.923: 2, 2.472: 2, 3.049: 2, 1.745: 3, 1.432: 113, 2.119: 2, 2.786: 8, 1.761: 123, 2.784: 3, 2.222: 9, 2.546: 2, 1.955: 3, 0.803: 10, 2.662: 2, 2.374: 25, 2.009: 126, 2.281: 20, 2.105: 39, 2.208: 69, 2.576: 2, 2.705: 2, 1.29: 12, 2.753: 7, 2.629: 12, 2.834: 9, 2.797: 6, 2.509: 11, 2.573: 5, 2.696: 3, 2.517: 23, 2.551: 5, 2.943: 5, 2.375: 4, 1.894: 119, 2.527: 3, 3.006: 6, 2.591: 4, 2.852: 3, 2.045: 2, 1.636: 2, 0.943: 6, 2.323: 3, 0.0: 51, 2.187: 1, 1.98: 5, 1.58: 3, 1.255: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
