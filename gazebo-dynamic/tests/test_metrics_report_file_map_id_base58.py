"""metrics_report.py identifier base58 profile vs FILE_MAP.md (#8094). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def b58(i):
    n = len(i)
    if n <= 1: return 0.0
    val = int.from_bytes(i.encode(), "big")
    digits = 0
    while val > 0:
        digits += 1; val //= 58
    return round(max(digits, 1) * 8 / n, 3)
class IdBase58(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(b58(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({10.909: 34, 11.2: 177, 11.556: 25, 11.333: 27, 10.667: 281, 12.0: 169, 10.8: 3, 11.429: 69, 10.857: 22, 11.0: 58, 11.294: 2, 11.111: 2, 11.048: 5, 10.88: 3, 11.077: 9, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
