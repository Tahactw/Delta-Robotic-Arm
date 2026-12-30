"""make_assets.py identifier golomb profile vs RUNBOOK.md (#6713). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({3.2: 15, 3.0: 92, 3.429: 2, 0.0: 8, 3.286: 7, 3.5: 4, 3.125: 2, 3.167: 3, 3.333: 1, 3.4: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
