"""metrics_report.py identifier herfindahl concentration vs FILE_MAP.md (#4554). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def herfindahl(i):
    c = Counter(i)
    n = len(i)
    return round(sum((v / n) ** 2 for v in c.values()), 3)
class IdHerfindahl(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(herfindahl(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.157: 7, 0.107: 11, 0.12: 17, 0.18: 2, 0.136: 10, 0.084: 2, 0.125: 25, 0.076: 2, 0.235: 3, 0.333: 113, 0.174: 2, 0.097: 8, 0.25: 118, 0.09: 3, 0.16: 13, 0.265: 5, 0.111: 14, 0.21: 3, 0.556: 10, 0.112: 14, 0.143: 25, 0.2: 126, 0.156: 20, 0.184: 39, 0.167: 69, 0.114: 2, 0.099: 2, 0.375: 12, 0.1: 7, 0.092: 9, 0.093: 6, 0.124: 16, 0.102: 5, 0.094: 3, 0.083: 5, 0.14: 4, 0.222: 119, 0.122: 3, 0.078: 6, 0.091: 3, 0.188: 2, 0.312: 2, 0.5: 6, 1.0: 51, 0.219: 5, 0.278: 3, 0.36: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
