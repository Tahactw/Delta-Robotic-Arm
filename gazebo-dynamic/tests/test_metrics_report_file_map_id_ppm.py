"""metrics_report.py identifier ppm profile vs FILE_MAP.md (#6534). Static."""
import ast, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def ppm(i):
    n = len(i)
    if n <= 1: return 0.0
    ctx = defaultdict(Counter); bits = 0.0
    for j, ch in enumerate(i):
        c = i[j - 1] if j else ""
        cnt = ctx[c]; tot = sum(cnt.values())
        p = (cnt[ch] + 1) / (tot + 27)
        bits -= math.log2(p); cnt[ch] += 1
    return round(bits / n, 3)
class IdPpm(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(ppm(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({4.769: 9, 4.76: 29, 4.676: 2, 4.761: 42, 4.758: 4, 4.764: 130, 4.778: 3, 4.755: 527, 4.774: 3, 4.771: 8, 4.762: 54, 4.772: 3, 4.695: 4, 4.656: 2, 4.714: 2, 4.768: 9, 4.759: 15, 4.735: 5, 4.744: 3, 4.765: 10, 4.77: 7, 4.655: 6, 4.767: 4, 4.643: 2, 4.649: 2, 0.0: 51, 4.665: 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
