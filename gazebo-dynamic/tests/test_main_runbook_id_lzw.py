"""main.py identifier lzw profile vs RUNBOOK.md (#6862). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def lzw(i):
    n = len(i)
    if n <= 1: return 0.0
    dictionary = set(i); w = i[0]; codes = 0
    for ch in i[1:]:
        if w + ch in dictionary: w = w + ch
        else:
            codes += 1; dictionary.add(w + ch); w = ch
    codes += 1
    return round(codes / n, 3)
class IdLzw(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lzw(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.0: 757, 0.889: 2, 0.929: 4, 0.909: 3, 0.833: 4, 0.0: 120, 0.9: 2, 0.917: 2, 0.875: 3, 0.95: 6}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
