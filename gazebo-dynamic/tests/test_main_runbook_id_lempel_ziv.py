"""main.py identifier lempel_ziv profile vs RUNBOOK.md (#6472). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def lempel_ziv(i):
    n = len(i)
    if n <= 1: return 0.0
    seen = set(); phrases = 0; j = 0
    while j < n:
        k = j + 1
        while k <= n and i[j:k] in seen: k += 1
        seen.add(i[j:k]); phrases += 1; j = k
    return round(phrases / n, 3)
class IdLempelZiv(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(lempel_ziv(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.833: 50, 0.923: 5, 1.0: 591, 0.889: 13, 0.714: 7, 0.917: 3, 0.857: 17, 0.786: 3, 0.846: 5, 0.875: 13, 0.818: 7, 0.867: 4, 0.778: 17, 0.0: 120, 0.9: 6, 0.75: 12, 0.8: 20, 0.667: 1, 0.85: 6, 0.909: 2, 0.769: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
