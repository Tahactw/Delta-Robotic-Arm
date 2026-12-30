"""metrics_report.py identifier yule profile vs FILE_MAP.md (#5364). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def yule(i):
    c = Counter(i); n = len(i); s = sum(v * v for v in c.values())
    return round(10000 * (s - n) / (n * n), 3) if n > 1 else 0.0
class IdYule(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(yule(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({661.157: 7, 165.289: 11, 200.0: 17, 800.0: 2, 246.914: 10, 177.778: 2, 416.667: 2, 88.889: 2, 1234.568: 3, 0.0: 546, 826.446: 2, 138.889: 8, 400.0: 7, 493.827: 9, 1224.49: 5, 444.444: 2, 987.654: 3, 2222.222: 10, 408.163: 49, 312.5: 20, 553.633: 2, 432.099: 2, 1250.0: 12, 277.778: 12, 204.082: 9, 266.667: 6, 330.579: 11, 544.218: 5, 544.0: 3, 473.373: 5, 555.556: 119, 510.204: 3, 156.25: 6, 355.03: 4, 625.0: 2, 1875.0: 2, 600.0: 4, 937.5: 5, 1111.111: 3, 1600.0: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
