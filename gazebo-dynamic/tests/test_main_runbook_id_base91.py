"""main.py identifier base91 profile vs RUNBOOK.md (#8212). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def b91(i):
    n = len(i)
    if n <= 1: return 0.0
    bits = n * 8
    chars = 0
    while bits > 0:
        chars += 1; bits -= 13
        if bits > 0: chars += 1; bits -= 13
    return round(chars * 8 / n, 3)
class IdBase91(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(b91(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({5.333: 289, 4.923: 11, 5.714: 57, 6.0: 138, 5.143: 11, 6.4: 127, 8.0: 91, 5.0: 30, 5.091: 12, 0.0: 120, 5.6: 10, 5.2: 7}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
