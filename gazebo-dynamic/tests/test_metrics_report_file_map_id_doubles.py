"""metrics_report.py identifier double-letter distribution vs FILE_MAP.md (#4314). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
class IdDoubles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter()
        for i in ids:
            for a, b in zip(i, i[1:]):
                if a == b and a.isalpha():
                    cls.counts[a] += 1
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'e': 11, 'm': 13, 'g': 3, 'E': 2, 's': 3, 'd': 9, 'l': 6, 'r': 9, 'p': 33}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 89)
if __name__ == "__main__":
    unittest.main()
