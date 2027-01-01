"""make_assets.py identifier cpio profile vs RUNBOOK.md (#7493). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def cpio(i):
    n = len(i)
    if n <= 1: return 0.0
    total = 110 + len("id.txt") + 1 + n
    total = (total + 3) // 4 * 4 + 110 + len("TRAILER!!!") + 1
    total = (total + 511) // 512 * 512
    return round(total * 8 / n, 3)
class IdCpio(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(cpio(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({819.2: 15, 1024.0: 48, 1365.333: 25, 585.143: 9, 0.0: 8, 512.0: 6, 682.667: 4, 2048.0: 19, 409.6: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
