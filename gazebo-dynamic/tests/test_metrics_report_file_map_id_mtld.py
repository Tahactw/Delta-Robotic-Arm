"""metrics_report.py identifier mtld profile vs FILE_MAP.md (#5394). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def mtld(i):
    factors = 0.0; types = set(); tokens = 0
    for ch in i:
        types.add(ch); tokens += 1
        if tokens and len(types) / tokens <= 0.72:
            factors += 1; types = set(); tokens = 0
    if tokens:
        ttr = len(types) / tokens
        factors += (1 - ttr) / (1 - 0.72) if ttr < 1 else 0
    return round(len(i) / factors, 3) if factors else float(len(i))
class IdMtld(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(mtld(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({5.5: 7, 33.88: 11, 28.0: 17, 10.0: 15, 22.68: 10, 31.5: 2, 6.69: 2, 63.0: 2, 5.642: 3, 3.0: 123, 6.417: 2, 40.32: 8, 4.0: 127, 11.34: 3, 7.0: 30, 15.0: 2, 4.5: 3, 14.0: 16, 18.293: 2, 5.0: 131, 17.92: 20, 13.72: 39, 6.0: 105, 9.917: 2, 10.913: 2, 20.16: 9, 27.44: 9, 21.0: 11, 16.94: 11, 13.208: 3, 8.0: 26, 15.773: 9, 12.0: 8, 4.48: 3, 10.08: 86, 35.84: 6, 9.0: 6, 11.0: 3, 5.015: 2, 2.0: 6, 1.0: 51, 8.96: 4}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
