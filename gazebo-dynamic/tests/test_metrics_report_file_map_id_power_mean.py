"""metrics_report.py identifier power-mean profile vs FILE_MAP.md (#4884). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def power_mean(i):
    c = list(Counter(i).values())
    return round(math.sqrt(sum(v * v for v in c) / len(c)), 3)
class IdPowerMean(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(power_mean(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.648: 7, 1.14: 11, 1.155: 17, 1.604: 2, 1.173: 10, 1.209: 2, 1.414: 21, 1.102: 2, 1.949: 3, 1.0: 546, 1.732: 9, 1.128: 8, 1.664: 3, 1.363: 9, 1.612: 5, 1.581: 15, 1.683: 3, 1.483: 8, 1.195: 26, 1.225: 48, 1.633: 2, 1.265: 131, 1.323: 10, 1.291: 11, 2.023: 5, 2.13: 3, 1.449: 5, 1.549: 3, 1.378: 4, 2.0: 2, 1.512: 1, 1.528: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
