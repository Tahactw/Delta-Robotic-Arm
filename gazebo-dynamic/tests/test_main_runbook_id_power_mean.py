"""main.py identifier power-mean profile vs RUNBOOK.md (#4882). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({1.581: 19, 1.118: 4, 1.0: 639, 1.363: 10, 1.826: 2, 1.265: 52, 1.323: 27, 1.414: 30, 1.633: 4, 1.225: 28, 1.378: 4, 1.195: 12, 1.173: 13, 1.458: 5, 1.683: 11, 1.871: 6, 1.512: 2, 1.155: 3, 1.732: 3, 1.915: 2, 2.0: 3, 1.658: 1, 1.927: 1, 1.243: 1, 1.461: 6, 1.541: 2, 1.291: 1, 1.936: 5, 1.612: 1, 1.483: 1, 1.667: 1, 1.604: 1, 1.768: 1, 1.14: 1, 1.348: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
