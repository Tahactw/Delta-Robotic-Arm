"""closure_report.py identifier-initial distribution vs FILE_MAP.md (#3894). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class IdInitials(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(i[0] for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'p': 54, 's': 53, 'r': 21, 'f': 25, 'd': 16, 'm': 10, 'C': 6, 'i': 6, 'v': 20, 'o': 18, 'l': 19, 'h': 14, 't': 14, 'w': 9, 'a': 17, '_': 3, 'c': 8, 'j': 1, 'A': 1, 'e': 2, 'V': 4, 'b': 5, 'D': 1, 'g': 4, 'O': 1, 'u': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 333)
if __name__ == "__main__":
    unittest.main()
