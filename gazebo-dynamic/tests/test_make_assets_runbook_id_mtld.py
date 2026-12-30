"""make_assets.py identifier mtld profile vs RUNBOOK.md (#5393). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def mtld(i):
    factors = 0.0; types = set(); tokens = 0
    for ch in i:
        types.add(ch); tokens += 1
        if tokens and len(types) / tokens <= 0.72:
            factors += 1; types = set(); tokens = 0
    if tokens:
        ttr = len(types) / tokens
        factors += (1 - ttr) / (1 - 0.72) if ttr < 1 else 0
    return round(len(i) / factors, 3) if factors else float(len(i))
class IdMtld(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(mtld(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({5.0: 15, 4.0: 48, 3.0: 25, 7.0: 6, 1.0: 8, 8.0: 4, 5.015: 2, 10.08: 3, 2.0: 19, 6.0: 1, 13.72: 3, 14.0: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
