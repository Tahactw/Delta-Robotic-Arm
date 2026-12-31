"""make_assets.py identifier burstiness profile vs RUNBOOK.md (#5213). Static."""
import ast, statistics, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def burstiness(i):
    runs = []; cur = 1
    for a, b in zip(i, i[1:]):
        if a == b: cur += 1
        else: runs.append(cur); cur = 1
    runs.append(cur)
    mu = statistics.mean(runs); sd = statistics.pstdev(runs)
    return round((sd - mu) / (sd + mu), 3) if sd + mu else 0.0
class IdBurstiness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(burstiness(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({-1.0: 128, -0.478: 6, -0.559: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
