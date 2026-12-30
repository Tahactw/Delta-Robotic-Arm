"""metrics_report.py identifier rarefaction profile vs FILE_MAP.md (#5094). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def rarefaction(i):
    c = Counter(i); n = len(i); m = n // 2
    if m == 0: return float(len(c))
    tot = 0.0
    for v in c.values():
        if n - v < m: tot += 1.0
        else: tot += 1 - math.comb(n - v, m) / math.comb(n, m)
    return round(tot, 3)
class IdRarefaction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(rarefaction(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({4.273: 7, 4.818: 11, 4.778: 17, 4.194: 2, 3.833: 10, 6.6: 2, 5.318: 2, 6.8: 2, 3.214: 3, 1.0: 180, 4.152: 2, 5.773: 8, 2.0: 244, 8.211: 3, 3.667: 9, 2.6: 8, 6.0: 7, 3.381: 3, 6.077: 8, 6.173: 2, 3.0: 94, 3.786: 20, 2.857: 39, 6.518: 2, 7.456: 2, 1.833: 12, 5.0: 10, 5.545: 12, 6.538: 9, 6.4: 6, 4.636: 11, 7.609: 5, 8.795: 3, 4.0: 23, 5.301: 5, 4.556: 4, 2.8: 119, 5.942: 3, 7.533: 6, 5.423: 4, 3.571: 2, 2.986: 2, 4.417: 3, 4.333: 1, 3.429: 5, 1.8: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
