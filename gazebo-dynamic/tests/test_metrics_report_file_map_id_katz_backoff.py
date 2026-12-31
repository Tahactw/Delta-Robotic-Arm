"""metrics_report.py identifier katz_backoff profile vs FILE_MAP.md (#6324). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def katz_backoff(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1: return 0.0
    d = 0.5; alpha = 1 - d * S / n
    ps = [max(v - d, 0) / n + (1 - alpha) / S for v in vals]
    return round(-sum(p * math.log(p) for p in ps if p > 0), 3)
class IdKatzBackoff(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(katz_backoff(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.894: 7, 2.272: 11, 2.164: 17, 1.834: 2, 2.043: 10, 2.523: 2, 2.138: 2, 2.616: 2, 1.523: 3, 1.099: 113, 1.846: 2, 2.369: 8, 1.386: 120, 2.484: 3, 1.889: 9, 1.475: 5, 2.246: 2, 1.677: 3, 0.637: 10, 2.243: 8, 2.305: 2, 1.946: 25, 1.609: 126, 1.906: 20, 1.748: 39, 1.792: 69, 2.282: 2, 2.399: 2, 1.04: 12, 2.303: 7, 2.254: 12, 2.441: 9, 2.431: 6, 2.146: 11, 2.335: 5, 2.456: 3, 2.079: 23, 2.205: 5, 2.485: 5, 2.025: 4, 1.561: 119, 2.206: 3, 2.599: 6, 2.245: 4, 2.398: 3, 1.733: 2, 0.693: 6, 1.973: 3, 0.0: 51, 1.887: 1, 1.667: 5, 1.33: 3, 1.055: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
