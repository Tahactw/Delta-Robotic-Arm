"""metrics_report.py identifier yenc profile vs FILE_MAP.md (#7944). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({8.0: 741, 9.6: 16, 9.455: 24, 9.067: 6, 9.333: 27, 9.778: 3, 10.286: 8, 9.143: 20, 10.0: 7, 8.941: 2, 8.889: 2, 10.133: 6, 9.524: 5, 9.28: 3, 9.231: 9, 9.0: 3, 16.0: 2, 0.0: 51, 10.667: 2}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
