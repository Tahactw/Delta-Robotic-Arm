"""metrics_report.py identifier ar profile vs FILE_MAP.md (#7524). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def ar(i):
    n = len(i)
    if n <= 1: return 0.0
    total = 8 + 60 + len("id.txt/") + n
    total += total % 2
    return round(total * 8 / n, 3)
class IdAr(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(ar(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({62.545: 34, 68.8: 34, 74.667: 25, 48.0: 12, 58.667: 27, 208.0: 123, 160.0: 130, 38.4: 3, 93.714: 69, 51.429: 22, 128.0: 131, 84.0: 52, 109.333: 191, 43.294: 2, 41.778: 2, 36.571: 5, 32.0: 3, 54.154: 9, 46.0: 6, 312.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
