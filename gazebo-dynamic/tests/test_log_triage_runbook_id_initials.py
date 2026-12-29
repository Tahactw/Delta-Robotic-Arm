"""log_triage.py identifier-initial distribution vs RUNBOOK.md (#3892). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({'D': 35, 'S': 15, 'T': 12, '_': 15, 't': 92, 'c': 96, 'r': 103, 's': 131, 'p': 60, 'm': 41, 'F': 2, 'R': 2, 'E': 2, 'd': 37, 'v': 23, 'f': 48, 'i': 57, 'u': 3, 'a': 69, 'b': 32, 'l': 34, 'k': 6, 'e': 18, 'o': 16, 'j': 11, 'O': 11, 'P': 9, 'g': 12, 'w': 6, 'n': 6, 'V': 2, 'A': 1, 'U': 2, 'J': 1, 'h': 2, 'z': 2}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 1014)
if __name__ == "__main__":
    unittest.main()
