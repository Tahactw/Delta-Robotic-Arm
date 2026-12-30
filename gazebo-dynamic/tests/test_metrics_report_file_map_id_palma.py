"""metrics_report.py identifier palma ratio vs FILE_MAP.md (#4674). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def palma(i):
    c = sorted(Counter(i).values())
    total = sum(c)
    n = len(c)
    bottom = sum(c[:max(1, math.ceil(0.4 * n))])
    top = sum(c[n - max(1, math.ceil(0.1 * n)):])
    return round((top / total) / (bottom / total), 3)
class IdPalma(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(palma(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.667: 91, 0.5: 440, 1.0: 210, 1.5: 8, 0.6: 8, 0.833: 3, 2.0: 12, 0.333: 94, 1.2: 2, 0.25: 30, 0.8: 15, 0.857: 5, 0.75: 11, 0.4: 8}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
