"""metrics_report.py identifier golomb profile vs FILE_MAP.md (#6714). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def golomb(i):
    n = len(i); c = Counter(i)
    if len(c) <= 1: return 0.0
    rank = {ch: r for r, (ch, _) in enumerate(c.most_common())}
    bits = sum(v * ((rank[ch] // 4) + 1 + 2) for ch, v in c.items())
    return round(bits / n, 3)
class IdGolomb(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(golomb(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({3.273: 9, 3.727: 11, 3.6: 19, 3.3: 3, 3.444: 10, 4.0: 7, 3.5: 25, 4.2: 2, 3.111: 3, 3.0: 267, 3.833: 8, 3.85: 3, 3.333: 78, 3.143: 5, 3.222: 3, 3.571: 11, 3.714: 2, 3.429: 25, 3.2: 126, 3.375: 20, 3.286: 39, 3.588: 2, 3.722: 2, 3.8: 13, 3.667: 17, 3.857: 9, 3.545: 11, 3.76: 3, 3.615: 9, 3.4: 7, 3.167: 119, 4.125: 6, 3.909: 3, 3.25: 7, 3.125: 2, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
