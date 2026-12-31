"""metrics_report.py identifier jelinek_mercer profile vs FILE_MAP.md (#6294). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def jelinek_mercer(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    lam = 0.1
    ps = [(1 - lam) * v / n + lam / S for v in vals]
    return round(-sum(p * math.log(p) for p in ps), 3)
class IdJelinekMercer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(jelinek_mercer(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.904: 7, 2.277: 11, 2.17: 17, 1.855: 2, 2.05: 10, 2.531: 2, 2.149: 2, 2.62: 2, 1.54: 3, 1.099: 113, 1.865: 2, 2.374: 8, 1.386: 118, 2.5: 3, 1.9: 9, 1.499: 5, 2.257: 2, 1.698: 3, 0.647: 10, 2.254: 8, 2.321: 2, 1.946: 25, 1.609: 126, 1.913: 20, 1.756: 39, 1.792: 69, 2.304: 2, 2.415: 2, 1.051: 12, 2.303: 7, 2.263: 12, 2.449: 9, 2.441: 6, 2.155: 11, 2.347: 5, 2.477: 3, 2.079: 23, 2.222: 5, 2.485: 5, 2.035: 4, 1.57: 119, 2.223: 3, 2.606: 6, 2.256: 4, 2.398: 3, 1.744: 2, 1.426: 2, 0.693: 6, 1.991: 3, 0.0: 51, 1.898: 1, 1.689: 5, 1.341: 3, 1.064: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
