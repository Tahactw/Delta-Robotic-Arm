"""log_triage.py import statement kinds/module roots vs RUNBOOK.md (#2449). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def imports():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, kinds = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            kinds["Import"] += 1
            for a in n.names:
                roots[a.name.split(".")[0]] += 1
        elif isinstance(n, ast.ImportFrom):
            kinds["ImportFrom"] += 1
            roots[(n.module or "").split(".")[0]] += 1
    return roots, kinds
class Imports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.kinds = imports()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'__future__': 1, 'argparse': 1, 'csv': 1, 'json': 1, 'math': 1, 'statistics': 1, 'sys': 1, 'tempfile': 1, 'dataclasses': 1, 'pathlib': 1, 'typing': 1}))
        self.assertEqual(self.kinds, Counter({'ImportFrom': 4, 'Import': 7}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 11)
if __name__ == "__main__":
    unittest.main()
