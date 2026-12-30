"""metrics_report.py identifier recurrence profile vs FILE_MAP.md (#5304). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def recurrence(i):
    c = Counter(i)
    return round(sum(v for v in c.values() if v > 1) / len(i), 3)
class IdRecurrence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(recurrence(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.727: 7, 0.182: 11, 0.2: 17, 0.5: 23, 0.222: 10, 0.267: 2, 0.133: 2, 0.778: 3, 0.0: 546, 0.636: 2, 0.167: 8, 0.65: 3, 0.444: 9, 0.429: 5, 0.667: 15, 0.556: 3, 0.571: 8, 0.357: 2, 0.25: 26, 0.286: 48, 0.588: 2, 0.611: 2, 0.333: 131, 0.4: 10, 0.364: 11, 0.857: 5, 0.8: 8, 0.385: 5, 0.462: 4, 0.3: 3, 0.6: 1, 0.375: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
