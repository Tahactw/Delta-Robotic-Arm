"""metrics_report.py identifier lz4 profile vs FILE_MAP.md (#7014). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def lz4(i):
    n = len(i)
    if n <= 1: return 0.0
    bits = 0; j = 0; lit = 0
    while j < n:
        best = 0
        for start in range(max(0, j - 255), j):
            k = 0
            while j + k < n and i[start + k] == i[j + k] and start + k < j + k: k += 1
            if k > best: best = k
        if best >= 4:
            bits += 24 + 8 * lit; j += best; lit = 0
        else:
            lit += 1; j += 1
    bits += 8 + 8 * lit
    return round(bits / n, 3)
class IdLz4(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lz4(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({8.727: 34, 8.8: 34, 8.889: 25, 8.533: 12, 8.667: 27, 10.667: 123, 10.0: 130, 8.4: 3, 9.143: 69, 8.571: 22, 9.6: 131, 9.0: 52, 9.333: 191, 8.471: 2, 8.444: 2, 8.381: 5, 8.32: 3, 8.615: 9, 8.5: 6, 12.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
