"""validate_world.py call kwargs vs RUNBOOK.md (#1846). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def kwargs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Call):
            for k in n.keywords:
                out[k.arg if k.arg else "**"] += 1
    return out
class Kwargs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.kwargs = kwargs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_kwargs_exact(self):
        self.assertEqual(self.kwargs, Counter({'default_factory':3,'path':1,'key':1,'description':1,'nargs':1,'help':6,'action':5,'default':2,'metavar':2,'file':1,'indent':1}))
    def test_absent_from_doc(self):
        for name in ('default_factory', 'validate_world'):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.kwargs.values()), 24)
if __name__ == "__main__":
    unittest.main()
