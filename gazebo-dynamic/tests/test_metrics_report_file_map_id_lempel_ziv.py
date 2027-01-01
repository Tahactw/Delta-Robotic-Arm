"""metrics_report.py identifier lempel_ziv profile vs FILE_MAP.md (#6474). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({0.818: 10, 0.909: 21, 0.9: 21, 0.8: 10, 0.889: 19, 0.933: 4, 0.917: 17, 0.778: 6, 1.0: 527, 0.857: 59, 0.867: 8, 0.875: 31, 0.824: 2, 0.833: 119, 0.75: 12, 0.762: 5, 0.72: 3, 0.846: 9, 0.786: 3, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
