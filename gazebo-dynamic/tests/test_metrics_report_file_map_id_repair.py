"""metrics_report.py identifier repair profile vs FILE_MAP.md (#6594). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def repair(i):
    n = len(i)
    if n <= 1: return 0.0
    seq = list(i); rules = 0
    while True:
        pairs = Counter(zip(seq, seq[1:]))
        if not pairs: break
        pair, cnt = pairs.most_common(1)[0]
        if cnt < 2: break
        new = []; j = 0
        while j < len(seq):
            if j < len(seq) - 1 and (seq[j], seq[j + 1]) == pair:
                new.append(f"R{rules}"); j += 2
            else:
                new.append(seq[j]); j += 1
        seq = new; rules += 1
    return round((len(seq) + 2 * rules) / n, 3)
class IdRepair(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(repair(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({1.0: 886, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
