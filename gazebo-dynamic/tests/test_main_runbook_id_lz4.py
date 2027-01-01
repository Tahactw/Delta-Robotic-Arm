"""main.py identifier lz4 profile vs RUNBOOK.md (#7012). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({9.333: 118, 8.615: 11, 9.143: 57, 8.889: 42, 10.0: 138, 8.571: 11, 9.6: 127, 8.667: 17, 12.0: 91, 9.0: 30, 8.727: 12, 10.667: 107, 8.533: 4, 0.0: 120, 8.8: 10, 8.4: 7, 8.444: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
