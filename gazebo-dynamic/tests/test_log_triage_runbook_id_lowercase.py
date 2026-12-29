"""log_triage.py identifier-lowercase distribution vs RUNBOOK.md (#4072). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.counts, Counter({7: 77, 8: 54, 9: 82, 11: 16, 4: 141, 16: 20, 10: 60, 12: 12, 0: 25, 5: 117, 3: 135, 15: 15, 13: 24, 17: 5, 21: 4, 19: 4, 14: 9, 6: 129, 1: 78, 2: 7}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 1014)
if __name__ == "__main__":
    unittest.main()
