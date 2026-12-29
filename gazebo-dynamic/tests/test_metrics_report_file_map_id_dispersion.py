"""metrics_report.py identifier dispersion profile vs FILE_MAP.md (#5274). Static."""
import ast, statistics, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def dispersion(i):
    c = list(Counter(i).values())
    return round(statistics.pvariance(c) / statistics.mean(c), 3)
class IdDispersion(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(dispersion(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.156: 7, 0.082: 11, 0.089: 17, 0.371: 2, 0.097: 10, 0.113: 2, 0.167: 31, 0.062: 2, 0.311: 3, 0.0: 546, 0.338: 2, 0.076: 8, 0.262: 3, 0.159: 9, 0.457: 5, 0.389: 3, 0.171: 9, 0.299: 2, 0.107: 26, 0.119: 48, 0.396: 2, 0.278: 2, 0.133: 136, 0.15: 10, 0.141: 11, 0.234: 5, 0.437: 3, 0.315: 5, 0.314: 3, 0.162: 4, 0.9: 2, 0.35: 3, 0.417: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
