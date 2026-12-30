"""main.py identifier evenness profile vs RUNBOOK.md (#5062). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def evenness(i):
    c = Counter(i); n = len(i); k = len(c)
    if k <= 1: return 1.0
    return round(-sum((v / n) * math.log(v / n) for v in c.values()) / math.log(k), 3)
class IdEvenness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(evenness(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.959: 16, 0.989: 4, 1.0: 639, 0.971: 15, 0.931: 2, 0.97: 45, 0.961: 28, 0.973: 6, 0.976: 31, 0.975: 4, 0.98: 12, 0.983: 13, 0.978: 4, 0.936: 11, 0.882: 6, 0.979: 9, 0.946: 15, 0.949: 1, 0.985: 3, 0.96: 4, 0.865: 2, 0.861: 2, 0.967: 4, 0.952: 1, 0.935: 1, 0.981: 1, 0.969: 6, 0.948: 2, 0.977: 2, 0.921: 5, 0.917: 1, 0.918: 2, 0.963: 1, 0.966: 1, 0.937: 1, 0.943: 1, 0.958: 1, 0.987: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
