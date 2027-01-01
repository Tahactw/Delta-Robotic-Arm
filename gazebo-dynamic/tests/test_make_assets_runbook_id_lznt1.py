"""make_assets.py identifier lznt1 profile vs RUNBOOK.md (#7223). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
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
        self.assertEqual(self.counts, Counter({9.6: 19, 10.0: 48, 10.667: 25, 9.143: 9, 0.0: 8, 9.0: 6, 9.333: 4, 12.0: 19}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
