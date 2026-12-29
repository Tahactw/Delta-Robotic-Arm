"""log_triage.py identifier-length distribution vs RUNBOOK.md (#3802). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.lengths, Counter({9: 72, 10: 84, 13: 7, 5: 120, 18: 23, 8: 48, 11: 25, 14: 26, 4: 142, 23: 10, 26: 3, 24: 3, 16: 7, 3: 125, 17: 18, 19: 5, 21: 4, 15: 17, 6: 130, 7: 48, 1: 78, 12: 12, 2: 7}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total_unique_max(self):
        self.assertEqual(len(self.ids), 1014)
        self.assertEqual(len(set(self.ids)), 196)
        self.assertEqual(max(self.lengths), 26)
if __name__ == "__main__":
    unittest.main()
