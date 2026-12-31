"""metrics_report.py identifier quadragesary-escape profile vs FILE_MAP.md (#9745). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
def ico(v):
    d = []
    while v:
        r = v % 40; d.append("0123456789abcdefghijklmnopqrstuvwxyz"[r] if r < 36 else ("!" if r == 36 else ("@" if r == 37 else ("#" if r == 38 else "$")))); v //= 40
    return "".join(reversed(d)) or "0"
def xx(i):
    n = len(i)
    if n <= 1: return 0.0
    esc = "".join(chr(92) + "i" + ico(ord(c)).zfill(3) for c in i)
    return round(len(esc) * 8 / n, 3)
class IdQuadragesaryEscape(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(xx(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({40.0: 886, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
