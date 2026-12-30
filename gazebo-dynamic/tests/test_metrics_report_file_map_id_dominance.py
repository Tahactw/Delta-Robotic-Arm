"""metrics_report.py identifier dominance profile vs FILE_MAP.md (#5004). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def dominance(i):
    c = list(Counter(i).values())
    return round(max(c) / sum(c), 3)
class IdDominance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(dominance(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({0.182: 29, 0.2: 148, 0.3: 5, 0.222: 19, 0.133: 12, 0.167: 93, 0.333: 241, 0.273: 2, 0.25: 140, 0.15: 3, 0.429: 5, 0.667: 10, 0.143: 47, 0.214: 5, 0.286: 39, 0.176: 2, 0.5: 20, 0.1: 7, 0.16: 3, 0.125: 29, 0.231: 5, 0.083: 5, 0.154: 4, 0.091: 3, 1.0: 51, 0.375: 5, 0.4: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
