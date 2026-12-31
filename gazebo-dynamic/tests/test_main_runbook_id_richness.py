"""main.py identifier richness profile vs RUNBOOK.md (#5032). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def richness(i):
    return round(len(set(i)) / len(i), 3)
class IdRichness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(richness(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.667: 38, 0.923: 4, 1.0: 639, 0.778: 10, 0.643: 5, 0.833: 52, 0.8: 28, 0.75: 30, 0.786: 6, 0.857: 28, 0.769: 4, 0.875: 12, 0.889: 13, 0.727: 7, 0.7: 3, 0.9: 3, 0.6: 5, 0.625: 2, 0.583: 1, 0.846: 1, 0.818: 1, 0.571: 5, 0.714: 2, 0.55: 1, 0.692: 1, 0.615: 1, 0.909: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
