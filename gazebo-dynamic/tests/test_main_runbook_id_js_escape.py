"""main.py identifier js-escape profile vs RUNBOOK.md (#8453). Static."""
import ast, json, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def js(i):
    n = len(i)
    if n <= 1: return 0.0
    return round(len(json.dumps(i)) * 8 / n, 3)
class IdJsEscape(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(js(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({10.667: 118, 9.231: 11, 10.286: 57, 9.778: 42, 12.0: 138, 9.143: 11, 11.2: 127, 9.333: 17, 16.0: 91, 10.0: 30, 9.455: 12, 13.333: 107, 9.067: 4, 0.0: 120, 9.6: 10, 8.8: 7, 8.889: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
