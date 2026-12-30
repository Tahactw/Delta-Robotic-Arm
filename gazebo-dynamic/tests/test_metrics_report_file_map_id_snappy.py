"""metrics_report.py identifier snappy profile vs FILE_MAP.md (#7044). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def snappy(i):
    n = len(i)
    if n <= 1: return 0.0
    bits = 8; j = 0; lit = 0
    while j < n:
        best = 0
        for start in range(j):
            k = 0
            while j + k < n and i[start + k] == i[j + k] and start + k < j + k: k += 1
            if k > best: best = k
        if best >= 4:
            bits += 24 + 8 * lit; j += best; lit = 0
        else:
            lit += 1; j += 1
    bits += 8 + 8 * lit
    return round(bits / n, 3)
class IdSnappy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(snappy(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({9.455: 34, 9.6: 34, 9.778: 25, 9.067: 12, 9.333: 27, 13.333: 123, 12.0: 130, 8.8: 3, 10.286: 69, 9.143: 22, 11.2: 131, 10.0: 52, 10.667: 191, 8.941: 2, 8.889: 2, 8.762: 5, 8.64: 3, 9.231: 9, 9.0: 6, 16.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
