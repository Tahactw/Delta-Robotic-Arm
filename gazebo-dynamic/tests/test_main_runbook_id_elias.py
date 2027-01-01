"""main.py identifier elias profile vs RUNBOOK.md (#6772). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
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
        self.assertEqual(self.counts, Counter({3.167: 16, 5.385: 4, 4.0: 62, 4.143: 22, 3.778: 10, 3.5: 124, 3.333: 54, 3.0: 135, 4.5: 5, 2.5: 106, 4.786: 5, 4.571: 3, 3.571: 28, 4.769: 4, 3.8: 101, 3.75: 12, 4.222: 13, 4.182: 5, 5.2: 4, 5.545: 3, 0.0: 120, 4.625: 12, 4.833: 9, 3.9: 1, 5.3: 3, 4.25: 1, 4.6: 4, 2.8: 3, 2.2: 2, 5.0: 3, 2.75: 2, 3.625: 4, 3.917: 1, 3.583: 1, 5.077: 1, 5.4: 6, 3.909: 2, 4.545: 1, 2.857: 5, 2.0: 2, 3.429: 1, 4.944: 1, 4.231: 1, 4.909: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
