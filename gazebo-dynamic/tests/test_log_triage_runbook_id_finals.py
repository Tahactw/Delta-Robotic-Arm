"""log_triage.py identifier-final distribution vs RUNBOOK.md (#3922). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class IdFinals(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(i[-1] for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'r': 125, 'e': 123, 's': 215, 'n': 49, 'g': 7, 'y': 35, 'd': 74, 't': 154, 'P': 3, 'M': 6, 'S': 10, 'T': 3, 'R': 3, 'k': 26, 'x': 11, 'm': 22, 'p': 12, 'w': 14, 'h': 38, 'l': 24, 'v': 8, '_': 3, 'f': 14, 'i': 13, 'c': 16, 'b': 2, 'a': 2, 'u': 2}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 1014)
if __name__ == "__main__":
    unittest.main()
