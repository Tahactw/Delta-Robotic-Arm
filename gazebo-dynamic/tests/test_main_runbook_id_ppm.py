"""main.py identifier ppm profile vs RUNBOOK.md (#6532). Static."""
import ast, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({4.764: 50, 4.759: 4, 4.755: 591, 4.65: 2, 4.784: 2, 4.698: 4, 4.77: 5, 4.767: 12, 4.761: 11, 4.678: 3, 4.597: 4, 4.765: 21, 4.772: 11, 4.778: 7, 0.0: 120, 4.762: 12, 4.665: 2, 4.768: 13, 4.68: 1, 4.76: 4, 4.776: 3, 4.649: 2, 4.643: 1, 4.693: 1, 4.781: 1, 4.763: 1, 4.721: 6, 4.785: 5, 4.783: 1, 4.771: 2, 4.766: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
