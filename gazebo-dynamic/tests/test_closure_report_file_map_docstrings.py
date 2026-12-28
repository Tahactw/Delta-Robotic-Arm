"""closure_report.py docstring kinds/line counts vs FILE_MAP.md (#2901). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def docstrings():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    kinds, lines = Counter(), Counter()
    def visit(node, kind):
        d = ast.get_docstring(node)
        if d is not None:
            kinds[kind] += 1
            lines[len(d.splitlines())] += 1
    visit(tree, "module")
    for n in ast.walk(tree):
        if isinstance(n, ast.ClassDef):
            visit(n, "class")
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            visit(n, "function")
    return kinds, lines
class Docstrings(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.kinds, cls.lines = docstrings()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_kinds_exact(self):
        self.assertEqual(self.kinds, Counter({'module': 1, 'function': 1}))
        self.assertEqual(self.lines, Counter({22: 1, 1: 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.kinds.values()), 2)
if __name__ == "__main__":
    unittest.main()
