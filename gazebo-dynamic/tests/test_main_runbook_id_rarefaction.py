"""main.py identifier rarefaction profile vs RUNBOOK.md (#5092). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def rarefaction(i):
    c = Counter(i); n = len(i); m = n // 2
    if m == 0: return float(len(c))
    tot = 0.0
    for v in c.values():
        if n - v < m: tot += 1.0
        else: tot += 1 - math.comb(n - v, m) / math.comb(n, m)
    return round(tot, 3)
class IdRarefaction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(rarefaction(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({2.6: 17, 5.808: 4, 3.0: 81, 3.667: 10, 2.0: 222, 5.503: 2, 2.8: 43, 1.9: 23, 5.318: 5, 1.0: 318, 6.173: 5, 5.846: 3, 2.857: 28, 5.423: 4, 3.786: 12, 3.833: 13, 4.455: 5, 6.4: 4, 3.381: 11, 5.0: 6, 4.0: 14, 3.183: 6, 5.545: 9, 4.333: 4, 1.833: 15, 4.417: 1, 5.091: 1, 4.778: 3, 1.8: 3, 1.7: 2, 2.986: 2, 3.571: 4, 4.955: 1, 4.591: 1, 5.615: 1, 8.684: 6, 4.636: 1, 2.457: 5, 7.536: 1, 2.714: 1, 7.456: 1, 4.986: 1, 4.194: 1, 4.916: 1, 4.818: 1, 6.308: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
