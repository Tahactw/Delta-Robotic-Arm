"""metrics_report.py identifier richness profile vs FILE_MAP.md (#5034). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({0.636: 9, 0.909: 11, 0.9: 17, 0.7: 3, 0.889: 10, 0.867: 2, 0.75: 21, 0.933: 2, 0.556: 3, 1.0: 546, 0.917: 8, 0.65: 3, 0.778: 9, 0.714: 16, 0.667: 20, 0.786: 2, 0.875: 26, 0.857: 48, 0.647: 2, 0.833: 131, 0.8: 13, 0.818: 11, 0.524: 5, 0.52: 3, 0.769: 9, 0.625: 2, 0.6: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
