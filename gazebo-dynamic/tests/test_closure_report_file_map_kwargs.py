"""closure_report.py call kwargs vs FILE_MAP.md (#1847). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.kwargs, Counter({'description':1,'nargs':1,'help':1,'type':2,'default':2,'action':1,'newline':1,'encoding':1,'file':2}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.kwargs.values()), 12)
if __name__ == "__main__":
    unittest.main()
