"""main.py identifier yenc profile vs RUNBOOK.md (#7942). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def yenc(i):
    n = len(i)
    if n <= 1: return 0.0
    esc = sum(1 for ch in i if ch in "._" or not ch.isalnum())
    return round((n + 2 * esc) * 8 / n, 3)
class IdYenc(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(yenc(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({8.0: 600, 9.231: 6, 10.667: 20, 10.286: 24, 9.778: 14, 9.143: 6, 9.333: 11, 12.0: 12, 10.462: 4, 11.2: 34, 10.0: 17, 10.909: 3, 9.067: 4, 13.333: 4, 9.455: 7, 0.0: 120, 9.6: 14, 16.0: 2, 8.889: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
