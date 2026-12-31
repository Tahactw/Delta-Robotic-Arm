"""metrics_report.py identifier chao_bunge profile vs FILE_MAP.md (#5754). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def chao_bunge(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    num = sum(k * k * vals.count(k) for k in range(1, 11))
    den = sum(k * (k - 1) * vals.count(k) for k in range(1, 11))
    if den == 0: return float(S)
    return round(S + vals.count(1) ** 2 * num / den, 3)
class IdChaoBunge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(chao_bunge(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({28.375: 7, 536.5: 11, 393.0: 17, 63.25: 2, 277.5: 10, 587.75: 2, 117.0: 2, 1450.5: 2, 12.6: 3, 3.0: 113, 40.6: 2, 711.0: 8, 4.0: 118, 123.25: 3, 88.25: 9, 39.667: 5, 72.5: 2, 40.0: 3, 4.5: 10, 109.0: 8, 233.75: 2, 7.0: 25, 5.0: 126, 187.0: 20, 118.5: 39, 6.0: 69, 112.062: 2, 124.0: 2, 15.0: 12, 10.0: 7, 266.0: 12, 462.0: 9, 295.5: 6, 192.75: 11, 27.875: 5, 56.382: 3, 8.0: 23, 178.0: 5, 12.0: 5, 134.0: 4, 69.0: 119, 127.6: 3, 734.0: 6, 165.167: 4, 11.0: 3, 54.0: 2, 31.667: 2, 2.0: 6, 138.667: 3, 1.0: 51, 49.667: 1, 64.333: 5, 14.0: 3, 5.25: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
