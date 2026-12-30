"""metrics_report.py identifier brunet profile vs FILE_MAP.md (#5424). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def brunet(i):
    return round(len(i) ** (len(set(i)) ** -0.172), 3)
class IdBrunet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(brunet(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({5.561: 9, 5.021: 11, 4.845: 17, 5.195: 3, 4.648: 10, 5.709: 2, 5.49: 2, 5.584: 2, 5.29: 3, 2.483: 113, 5.181: 8, 2.981: 118, 6.87: 3, 4.817: 9, 4.373: 5, 6.187: 2, 5.025: 3, 2.652: 10, 5.906: 11, 5.738: 2, 4.025: 25, 3.388: 126, 4.428: 20, 4.178: 39, 3.731: 69, 6.525: 2, 6.587: 2, 3.151: 12, 4.71: 7, 5.324: 12, 5.591: 9, 5.849: 6, 5.172: 11, 7.505: 5, 7.93: 3, 4.281: 23, 5.619: 9, 5.056: 5, 5.004: 7, 3.89: 119, 5.818: 6, 4.891: 3, 4.609: 7, 4.839: 2, 1.85: 6, 1.0: 51, 4.103: 3, 3.79: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
