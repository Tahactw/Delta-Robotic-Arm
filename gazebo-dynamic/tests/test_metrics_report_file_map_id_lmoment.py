"""metrics_report.py identifier lmoment profile vs FILE_MAP.md (#4914). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def lmoment(i):
    c = sorted(Counter(i).values())
    n = len(c)
    if n == 1:
        return 0.0
    b0 = sum(c) / n
    b1 = sum(v * (idx / (n - 1)) for idx, v in enumerate(c)) / n
    l2 = 2 * b1 - b0
    return round(l2 / b0, 3) if b0 else 0.0
class IdLmoment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lmoment(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.182: 7, 0.091: 11, 0.1: 17, 0.267: 2, 0.111: 10, 0.122: 2, 0.188: 2, 0.067: 2, 0.278: 3, 0.0: 546, 0.273: 5, 0.083: 8, 0.225: 3, 0.185: 11, 0.286: 5, 0.289: 3, 0.333: 10, 0.19: 8, 0.2: 18, 0.125: 20, 0.143: 39, 0.271: 2, 0.232: 2, 0.25: 17, 0.148: 12, 0.13: 9, 0.164: 6, 0.159: 11, 0.214: 5, 0.171: 4, 0.167: 119, 0.238: 3, 0.115: 6, 0.179: 4, 0.375: 2, 0.222: 3}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
