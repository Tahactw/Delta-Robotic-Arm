"""metrics_report.py identifier basharin profile vs FILE_MAP.md (#6024). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def basharin(i):
    c = Counter(i); vals = list(c.values()); n = len(i)
    return round(sum(v / n * (math.log(v / n)) ** 2 for v in vals) - (sum(v / n * math.log(v / n) for v in vals)) ** 2, 3)
class IdBasharin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(basharin(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.095: 7, 0.071: 11, 0.077: 22, 0.239: 2, 0.083: 10, 0.094: 2, 0.12: 16, 0.056: 2, 0.161: 3, 0.0: 546, 0.2: 2, 0.067: 8, 0.16: 3, 0.119: 13, 0.296: 5, 0.107: 146, 0.238: 3, 0.118: 8, 0.215: 2, 0.09: 26, 0.098: 48, 0.236: 2, 0.173: 2, 0.115: 16, 0.111: 11, 0.208: 6, 0.223: 5, 0.48: 2, 0.253: 3, 0.283: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
