"""metrics_report.py identifier wad profile vs FILE_MAP.md (#7764). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def wad(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((28 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdWad(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(wad(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({34.182: 34, 36.8: 34, 40.0: 25, 27.2: 12, 32.0: 27, 104.0: 123, 80.0: 130, 22.4: 3, 49.143: 69, 28.571: 22, 65.6: 131, 44.0: 52, 56.0: 191, 24.941: 2, 24.0: 2, 21.714: 5, 19.52: 3, 30.154: 9, 26.0: 6, 152.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
