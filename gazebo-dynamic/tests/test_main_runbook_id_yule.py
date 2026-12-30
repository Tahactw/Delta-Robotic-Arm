"""main.py identifier yule profile vs RUNBOOK.md (#5362). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def yule(i):
    c = Counter(i); n = len(i); s = sum(v * v for v in c.values())
    return round(10000 * (s - n) / (n * n), 3) if n > 1 else 0.0
class IdYule(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(yule(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1111.111: 16, 118.343: 4, 0.0: 639, 493.827: 10, 816.327: 3, 555.556: 44, 800.0: 24, 416.667: 5, 408.163: 33, 510.204: 3, 355.03: 4, 312.5: 12, 246.914: 13, 495.868: 5, 266.667: 4, 987.654: 11, 1481.481: 6, 277.778: 9, 600.0: 4, 1250.0: 15, 200.0: 3, 1600.0: 3, 2400.0: 2, 1875.0: 2, 625.0: 4, 694.444: 1, 972.222: 1, 236.686: 1, 300.0: 6, 661.157: 2, 330.579: 1, 1632.653: 5, 1224.49: 1, 2222.222: 2, 432.099: 1, 710.059: 2, 165.289: 1, 306.122: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
