"""metrics_report.py identifier chao2 profile vs FILE_MAP.md (#5784). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def chao2(i):
    c = Counter(i); vals = list(c.values()); S = len(c)
    Q1 = vals.count(1); Q2 = vals.count(2)
    return round(S + (Q1 * (Q1 - 1)) / (2 * (Q2 + 1)), 3)
class IdChao2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(chao2(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({7.6: 7, 28.0: 36, 23.0: 17, 12.0: 2, 18.5: 10, 31.333: 2, 12.75: 2, 53.0: 2, 5.333: 3, 6.0: 113, 9.0: 5, 33.5: 8, 10.0: 118, 16.5: 3, 10.333: 9, 11.0: 46, 11.667: 2, 2.0: 10, 13.0: 12, 29.0: 5, 15.0: 126, 14.5: 20, 21.0: 75, 18.0: 2, 16.2: 2, 3.5: 12, 55.0: 7, 19.333: 12, 27.0: 9, 16.0: 16, 11.429: 5, 14.667: 3, 36.0: 29, 24.0: 5, 78.0: 5, 8.0: 121, 17.0: 3, 15.25: 4, 66.0: 3, 3.0: 11, 1.0: 51, 8.5: 1, 4.333: 3}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
