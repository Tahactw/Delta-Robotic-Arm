"""metrics_report.py identifier burrows_wheeler profile vs FILE_MAP.md (#6504). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def burrows_wheeler(i):
    n = len(i)
    if n <= 1: return 0.0
    s = i + "$"; rots = sorted(s[j:] + s[:j] for j in range(len(s)))
    last = "".join(r[-1] for r in rots)
    runs = 1 + sum(1 for a, b in zip(last, last[1:]) if a != b)
    return round(runs / len(last), 3)
class IdBurrowsWheeler(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(burrows_wheeler(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.0: 770, 0.846: 2, 0.9: 15, 0.917: 13, 0.875: 20, 0.933: 9, 0.944: 2, 0.947: 2, 0.8: 12, 0.909: 8, 0.889: 19, 0.923: 3, 0.941: 3, 0.0: 51, 0.778: 1, 0.857: 2, 0.833: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
