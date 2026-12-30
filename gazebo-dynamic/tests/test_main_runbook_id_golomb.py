"""main.py identifier golomb profile vs RUNBOOK.md (#6712). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({3.0: 385, 3.923: 4, 3.333: 71, 3.429: 24, 3.167: 43, 3.5: 20, 3.714: 6, 3.286: 28, 3.615: 4, 3.2: 99, 3.375: 12, 3.444: 13, 3.364: 7, 3.8: 7, 3.222: 17, 3.909: 3, 0.0: 120, 3.667: 11, 3.3: 3, 3.4: 1, 3.6: 3, 3.125: 2, 3.25: 5, 3.769: 1, 4.05: 6, 3.545: 1, 3.143: 2, 3.65: 1, 3.722: 1, 3.462: 1, 3.308: 1, 3.727: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
