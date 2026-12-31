"""metrics_report.py identifier lznt1 profile vs FILE_MAP.md (#7224). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def lznt1(i):
    n = len(i)
    if n <= 1: return 0.0
    bits = 0; j = 0; group = 0
    while j < n:
        if group == 0: bits += 8
        group = (group + 1) % 8
        best = 0
        for start in range(j):
            k = 0
            while j + k < n and i[start + k] == i[j + k] and start + k < j + k: k += 1
            if k > best: best = k
        if best >= 3:
            bits += 16; j += best
        else:
            bits += 8; j += 1
    return round(bits / n, 3)
class IdLznt1(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lznt1(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({9.455: 34, 9.6: 165, 9.778: 25, 9.067: 12, 9.333: 220, 10.667: 123, 10.0: 130, 9.2: 3, 9.143: 96, 9.0: 58, 9.412: 2, 9.28: 3, 9.231: 9, 12.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
