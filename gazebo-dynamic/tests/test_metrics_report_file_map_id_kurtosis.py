"""metrics_report.py identifier kurtosis profile vs FILE_MAP.md (#4764). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def kurtosis(i):
    c = list(Counter(i).values())
    mu = sum(c) / len(c)
    var = sum((v - mu) ** 2 for v in c) / len(c)
    if var == 0:
        return 0.0
    return round((sum((v - mu) ** 4 for v in c) / len(c)) / (var ** 2) - 3, 3)
class IdKurtosis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(kurtosis(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({-1.917: 8, 5.111: 11, 4.125: 17, 0.234: 2, 3.143: 13, 1.682: 2, -1.5: 21, 9.077: 2, -1.153: 3, 0.0: 546, -0.636: 2, 6.1: 8, -0.445: 3, -1.1: 9, 0.25: 138, -2.0: 15, -0.367: 3, -1.833: 8, 2.806: 2, 2.167: 26, 1.2: 53, -0.653: 2, -0.24: 2, -0.667: 10, -0.214: 11, -0.772: 5, -0.284: 3, 2.15: 5, 0.612: 3, -1.238: 4}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
