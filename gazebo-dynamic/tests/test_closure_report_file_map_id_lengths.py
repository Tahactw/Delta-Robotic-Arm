"""closure_report.py identifier-length distribution vs FILE_MAP.md (#3804). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class IdLengths(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.ids = ids
        cls.lengths = Counter(len(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({10: 22, 9: 7, 12: 6, 11: 2, 6: 60, 13: 2, 4: 73, 5: 59, 3: 47, 7: 28, 1: 9, 8: 8, 14: 1, 2: 9}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total_unique_max(self):
        self.assertEqual(len(self.ids), 333)
        self.assertEqual(len(set(self.ids)), 93)
        self.assertEqual(max(self.lengths), 14)
if __name__ == "__main__":
    unittest.main()
