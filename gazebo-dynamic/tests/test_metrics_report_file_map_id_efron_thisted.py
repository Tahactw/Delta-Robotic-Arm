"""metrics_report.py identifier efron_thisted profile vs FILE_MAP.md (#5814). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def efron_thisted(i):
    c = Counter(i)
    return round(len(c) + list(c.values()).count(1), 3)
class IdEfronThisted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(efron_thisted(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({10: 138, 19: 13, 17: 24, 12: 80, 15: 17, 24: 7, 27: 2, 7: 3, 6: 116, 11: 47, 21: 14, 8: 118, 20: 12, 9: 126, 3: 10, 16: 42, 14: 34, 13: 20, 18: 22, 5: 12, 22: 12, 26: 6, 4: 11, 2: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
