"""metrics_report.py identifier stupid_backoff profile vs FILE_MAP.md (#6354). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def stupid_backoff(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    a = 0.4
    ps = [v / n if v > 0 else a / S for v in vals] + [a / S] * S
    t = sum(ps); ps = [p / t for p in ps]
    return round(-sum(p * math.log(p) for p in ps), 3)
class IdStupidBackoff(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(stupid_backoff(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.507: 7, 2.879: 11, 2.772: 17, 2.465: 2, 2.652: 10, 3.133: 2, 2.753: 2, 3.221: 2, 2.146: 3, 1.697: 113, 2.473: 2, 2.976: 8, 1.985: 118, 3.106: 3, 2.504: 9, 2.112: 5, 2.86: 6, 2.308: 3, 1.251: 10, 2.858: 8, 2.93: 2, 2.544: 25, 2.208: 126, 2.516: 20, 2.359: 39, 2.39: 69, 2.914: 2, 3.022: 2, 1.655: 12, 2.901: 7, 2.866: 12, 3.052: 9, 3.045: 6, 2.759: 11, 2.951: 5, 3.086: 3, 2.678: 23, 2.831: 5, 3.083: 5, 2.639: 4, 2.173: 119, 2.832: 3, 3.209: 6, 2.996: 3, 2.348: 2, 2.048: 2, 1.291: 6, 2.602: 3, 0.0: 51, 2.502: 1, 2.301: 5, 1.944: 3, 1.666: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
