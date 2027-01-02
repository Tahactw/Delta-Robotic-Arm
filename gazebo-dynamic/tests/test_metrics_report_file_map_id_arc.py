"""metrics_report.py identifier arc profile vs FILE_MAP.md (#7674). Static."""
import ast, unittest, zlib
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def arc(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((44 + len(zlib.compress(i.encode(), 9))) * 8 / n, 3)
class IdArc(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(arc(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({45.818: 34, 49.6: 34, 54.222: 25, 35.733: 12, 42.667: 27, 146.667: 123, 112.0: 130, 28.8: 3, 67.429: 69, 37.714: 22, 91.2: 131, 60.0: 52, 77.333: 191, 32.471: 2, 31.111: 2, 27.81: 5, 24.64: 3, 40.0: 9, 34.0: 6, 216.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
