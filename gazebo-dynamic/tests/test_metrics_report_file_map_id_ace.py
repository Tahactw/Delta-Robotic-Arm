"""metrics_report.py identifier ace profile vs FILE_MAP.md (#5664). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def ace(i):
    c = Counter(i); vals = list(c.values())
    rare = [v for v in vals if v <= 10]; S = len(c)
    if not rare: return float(S)
    Srare = len(rare); Sab = S - Srare; nrare = sum(rare)
    if nrare == 0: return float(S)
    f1 = vals.count(1); C = 1 - f1 / nrare
    if C <= 0: return float(S)
    num = sum(k * (k - 1) * vals.count(k) for k in range(1, 11))
    gamma = max(Srare / C * num / (nrare * (nrare - 1)) - 1, 0) if nrare > 1 else 0
    return round(Sab + Srare / C + f1 / C * gamma, 3)
class IdAce(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(ace(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({9.625: 7, 55.0: 11, 45.0: 17, 16.444: 2, 36.0: 10, 48.75: 2, 18.0: 2, 105.0: 2, 6.429: 3, 3.0: 123, 11.0: 5, 66.0: 8, 4.0: 118, 20.0: 7, 15.75: 9, 17.889: 5, 15.0: 121, 12.24: 3, 17.5: 8, 39.717: 2, 7.0: 25, 5.0: 126, 28.0: 20, 21.0: 39, 6.0: 84, 19.89: 2, 19.636: 2, 10.0: 7, 30.0: 18, 42.0: 9, 24.75: 11, 12.833: 5, 16.25: 3, 8.0: 23, 32.933: 5, 12.0: 7, 21.385: 3, 56.0: 6, 21.667: 4, 19.143: 2, 2.0: 6, 44.815: 3, 1.0: 51, 11.667: 1, 25.524: 5, 3.75: 5}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
