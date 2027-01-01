"""main.py identifier lznt1 profile vs RUNBOOK.md (#7222). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def lznt1(i):
    n = len(i)
    if n <= 1: return 0.0
    bits = 0; j = 0; group = 0
    while j < n:
        if group == 0: bits += 8
        group = (group + 1) % 8
        best = 0
        for start in range(j):
            k = 0
            while j + k < n and i[start + k] == i[j + k] and start + k < j + k: k += 1
            if k > best: best = k
        if best >= 3:
            bits += 16; j += best
        else:
            bits += 8; j += 1
    return round(bits / n, 3)
class IdLznt1(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lznt1(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({9.333: 136, 9.231: 11, 9.143: 68, 9.778: 42, 10.0: 138, 9.6: 137, 12.0: 91, 9.0: 30, 9.455: 12, 10.667: 107, 9.067: 4, 0.0: 120, 9.2: 7}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
