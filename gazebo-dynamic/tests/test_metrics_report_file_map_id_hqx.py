"""metrics_report.py identifier hqx profile vs FILE_MAP.md (#7854). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def hqx(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((68 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdHqx(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(hqx(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({63.273: 34, 68.8: 34, 75.556: 25, 48.533: 12, 58.667: 27, 210.667: 123, 160.0: 130, 38.4: 3, 94.857: 69, 51.429: 22, 129.6: 131, 84.0: 52, 109.333: 191, 43.765: 2, 41.778: 2, 36.952: 5, 32.32: 3, 54.769: 9, 46.0: 6, 312.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
