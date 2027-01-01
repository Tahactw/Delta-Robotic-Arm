"""main.py identifier burrows_wheeler profile vs RUNBOOK.md (#6502). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def burrows_wheeler(i):
    n = len(i)
    if n <= 1: return 0.0
    s = i + "$"; rots = sorted(s[j:] + s[:j] for j in range(len(s)))
    last = "".join(r[-1] for r in rots)
    runs = 1 + sum(1 for a, b in zip(last, last[1:]) if a != b)
    return round(runs / len(last), 3)
class IdBurrowsWheeler(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(burrows_wheeler(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.0: 663, 0.9: 17, 0.933: 7, 0.857: 24, 0.923: 7, 0.875: 19, 0.929: 4, 0.833: 8, 0.0: 120, 0.909: 4, 0.8: 9, 0.667: 3, 0.889: 4, 0.769: 1, 0.905: 6, 0.625: 5, 0.917: 1, 0.714: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
