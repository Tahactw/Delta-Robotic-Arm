"""main.py identifier hausser_strimmer profile vs RUNBOOK.md (#6052). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def hausser_strimmer(i):
    c = Counter(i); vals = list(c.values()); n = len(i); S = len(c)
    if S <= 1 or n <= 1: return 0.0
    den = (n - 1) * sum((1 / S - v / n) ** 2 for v in vals)
    lam = (1 - sum((v / n) ** 2 for v in vals)) / den if den else 0
    lam = max(0, min(1, lam))
    ps = [lam / S + (1 - lam) * v / n for v in vals]
    return round(-sum(p * math.log(p) for p in ps), 3)
class IdHausserStrimmer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(hausser_strimmer(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.386: 167, 2.485: 9, 1.792: 108, 1.946: 48, 2.197: 17, 1.609: 144, 0.693: 93, 2.398: 11, 2.303: 17, 2.079: 36, 1.099: 125, 0.0: 120, 1.605: 2, 2.708: 6}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
