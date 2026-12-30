"""metrics_report.py identifier harmonic profile vs FILE_MAP.md (#4854). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def harmonic(i):
    c = list(Counter(i).values())
    return round(len(c) / sum(1 / v for v in c), 3)
class IdHarmonic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(harmonic(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.4: 7, 1.053: 11, 1.059: 17, 1.2: 21, 1.067: 10, 1.083: 2, 1.037: 2, 1.5: 8, 1.0: 546, 1.312: 2, 1.048: 8, 1.322: 3, 1.167: 9, 1.154: 5, 1.333: 15, 1.241: 3, 1.25: 8, 1.119: 2, 1.077: 26, 1.091: 51, 1.269: 2, 1.286: 2, 1.111: 131, 1.143: 10, 1.125: 16, 1.65: 5, 1.545: 3, 1.132: 5, 1.176: 6, 1.273: 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
