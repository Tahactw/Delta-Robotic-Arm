"""make_assets.py identifier elias profile vs RUNBOOK.md (#6773). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({3.8: 15, 3.5: 44, 2.5: 23, 3.0: 24, 4.143: 2, 0.0: 8, 3.571: 7, 4.625: 4, 2.75: 2, 3.333: 3, 4.0: 1, 3.9: 4, 2.0: 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
