"""make_assets.py identifier 7z profile vs RUNBOOK.md (#7433). Static."""
import ast, lzma, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def sevenz(i):
    n = len(i)
    if n <= 1: return 0.0
    return round((32 + len(lzma.compress(i.encode(), format=lzma.FORMAT_ALONE, preset=6))) * 8 / n, 3)
class Id7z(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(sevenz(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({96.0: 15, 118.0: 48, 154.667: 25, 70.857: 9, 0.0: 8, 64.0: 3, 63.0: 3, 81.333: 4, 228.0: 19, 52.0: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
