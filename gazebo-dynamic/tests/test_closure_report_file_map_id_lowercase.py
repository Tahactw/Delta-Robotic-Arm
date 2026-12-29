"""closure_report.py identifier-lowercase distribution vs FILE_MAP.md (#4074). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class IdLowercase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(sum(ch.islower() for ch in i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({10: 14, 9: 9, 11: 6, 6: 64, 8: 14, 12: 3, 4: 76, 0: 6, 5: 59, 3: 47, 7: 16, 1: 9, 2: 10}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 333)
if __name__ == "__main__":
    unittest.main()
