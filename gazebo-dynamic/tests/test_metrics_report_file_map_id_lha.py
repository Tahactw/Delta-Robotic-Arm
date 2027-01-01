"""metrics_report.py identifier lha profile vs FILE_MAP.md (#7644). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def lha(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((22 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdLha(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lha(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({29.818: 34, 32.0: 34, 34.667: 25, 24.0: 12, 28.0: 27, 88.0: 123, 68.0: 130, 20.0: 3, 42.286: 69, 25.143: 22, 56.0: 131, 38.0: 52, 48.0: 191, 22.118: 2, 21.333: 2, 19.429: 5, 17.6: 3, 26.462: 9, 23.0: 6, 128.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
