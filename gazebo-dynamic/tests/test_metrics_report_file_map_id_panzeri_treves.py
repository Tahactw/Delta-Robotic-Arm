"""metrics_report.py identifier panzeri_treves profile vs FILE_MAP.md (#5964). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def panzeri_treves(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    H = -sum((v / n) * math.log(v / n) for v in vals)
    return round(H + (S - 1) / (2 * n) + (S * S - 1) / (12 * n * n), 3)
class IdPanzeriTreves(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(panzeri_treves(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.2: 7, 2.749: 11, 2.631: 17, 2.174: 2, 2.497: 10, 2.985: 2, 2.518: 2, 3.121: 2, 1.77: 3, 1.506: 113, 2.152: 2, 2.855: 8, 1.839: 118, 2.819: 3, 2.272: 9, 1.802: 5, 2.583: 2, 1.991: 3, 0.831: 10, 2.606: 8, 2.713: 2, 2.456: 25, 2.089: 126, 2.344: 20, 2.165: 39, 2.289: 69, 2.611: 2, 2.742: 2, 1.331: 12, 2.835: 7, 2.686: 12, 2.895: 9, 2.85: 6, 2.565: 11, 2.595: 5, 2.719: 3, 2.599: 23, 2.6: 5, 3.026: 5, 2.428: 4, 1.95: 119, 2.569: 3, 3.069: 6, 2.64: 4, 2.935: 3, 2.091: 2, 1.668: 2, 1.006: 6, 2.376: 3, 0.0: 51, 2.227: 1, 2.026: 5, 1.614: 3, 1.282: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
