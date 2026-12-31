"""main.py identifier basharin profile vs RUNBOOK.md (#6022). Static."""
import ast, math, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
def basharin(i):
    c = Counter(i); vals = list(c.values()); n = len(i)
    return round(sum(v / n * (math.log(v / n)) ** 2 for v in vals) - (sum(v / n * math.log(v / n) for v in vals)) ** 2, 3)
class IdBasharin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(basharin(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.107: 71, 0.063: 4, -0.0: 639, 0.119: 19, 0.333: 2, 0.115: 29, 0.12: 24, 0.215: 5, 0.098: 31, 0.09: 12, 0.083: 13, 0.238: 11, 0.475: 6, 0.253: 1, 0.077: 6, 0.29: 2, 0.48: 2, 0.206: 1, 0.242: 1, 0.102: 1, 0.186: 6, 0.235: 2, 0.111: 1, 0.207: 5, 0.296: 1, 0.192: 1, 0.118: 2, 0.173: 1, 0.3: 1, 0.239: 1, 0.171: 1, 0.071: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
