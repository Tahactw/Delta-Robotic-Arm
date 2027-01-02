"""metrics_report.py identifier elias profile vs FILE_MAP.md (#6774). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def elias(i):
    n = len(i); c = Counter(i)
    if len(c) <= 1: return 0.0
    rank = {ch: r + 1 for r, (ch, _) in enumerate(c.most_common())}
    def delta_len(x):
        b = x.bit_length(); return b + 2 * (b.bit_length() - 1)
    return round(sum(v * delta_len(rank[ch]) for ch, v in c.items()) / n, 3)
class IdElias(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(elias(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({3.909: 7, 4.909: 11, 4.6: 17, 3.5: 120, 4.222: 10, 5.467: 2, 4.5: 5, 5.733: 2, 3.222: 3, 3.0: 118, 3.545: 2, 5.167: 8, 5.1: 3, 3.778: 9, 4.8: 2, 3.333: 122, 2.0: 10, 4.786: 10, 4.143: 25, 3.8: 127, 3.75: 20, 3.571: 39, 4.0: 69, 4.706: 2, 4.944: 2, 2.5: 18, 5.3: 7, 4.833: 12, 5.286: 9, 5.2: 6, 4.545: 11, 4.905: 5, 4.96: 3, 4.625: 23, 4.538: 5, 5.75: 5, 4.2: 4, 5.625: 6, 4.769: 4, 5.545: 3, 3.625: 2, 2.75: 2, 3.9: 3, 0.0: 51, 3.25: 5, 3.167: 3, 2.8: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
