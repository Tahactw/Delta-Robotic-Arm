"""metrics_report.py identifier margalef profile vs FILE_MAP.md (#5484). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def margalef(i):
    return round((len(set(i)) - 1) / math.log(len(i)), 3) if len(i) > 1 else 0.0
class IdMargalef(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(margalef(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.502: 9, 3.753: 11, 3.474: 17, 2.606: 3, 3.186: 10, 4.431: 2, 3.219: 2, 4.801: 2, 1.82: 116, 4.024: 8, 2.164: 118, 4.006: 3, 2.731: 9, 2.056: 5, 3.323: 2, 2.276: 3, 0.91: 10, 3.41: 11, 3.789: 2, 3.083: 25, 2.485: 126, 2.885: 20, 2.569: 39, 2.791: 69, 3.53: 2, 3.806: 2, 1.443: 18, 3.909: 7, 3.622: 12, 4.168: 9, 4.062: 6, 3.336: 11, 3.285: 5, 3.728: 3, 3.366: 23, 3.509: 9, 4.427: 5, 3.04: 7, 2.232: 119, 4.689: 6, 4.17: 3, 2.404: 7, 1.924: 2, 0.0: 51, 1.674: 3, 1.243: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
