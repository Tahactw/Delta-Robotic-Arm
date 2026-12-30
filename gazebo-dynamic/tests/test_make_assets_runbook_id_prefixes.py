"""make_assets.py identifier-prefix distribution vs RUNBOOK.md (#4193). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
class IdPrefixes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(i.split("_")[0] or "_" for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'probe': 2, 'grab': 2, 'main': 2, 'ROOT': 4, 'VIDEO': 7, 'OUT': 7, 'dirname': 2, 'join': 7, 'path': 15, 'out': 2, 't': 5, 'name': 6, 'info': 7, 'dur': 7, 'moments': 4, 'res': 3, 'f': 3, '_': 2, 'run': 4, 'makedirs': 1, 'float': 1, 'print': 3, 'exists': 2, 'ev': 4, 'items': 1, 'sorted': 1, 'os': 15, 'abspath': 1, 'subprocess': 4, 'exit': 1, 'get': 1, 'listdir': 1, 'loads': 1, 'stdout': 1, 'sys': 1, 'getsize': 1, 'json': 2, 'load': 1, 'min': 1, 'max': 2, 'open': 1}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
