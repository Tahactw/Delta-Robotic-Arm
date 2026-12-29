"""validate_world.py identifier-case distribution vs RUNBOOK.md (#3833). Static."""
import ast, re, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def _case(i):
    if re.fullmatch(r"__\w+__", i): return "dunder"
    if re.fullmatch(r"[A-Z][A-Z0-9_]*", i): return "upper"
    if re.fullmatch(r"[A-Z][A-Za-z0-9]*", i): return "pascal"
    if re.fullmatch(r"[a-z][a-z0-9_]*", i): return "snake"
    if re.fullmatch(r"[a-z][A-Za-z0-9]*", i): return "camel"
    return "other"
class IdCases(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.cases = Counter(_case(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_cases_exact(self):
        self.assertEqual(self.cases, Counter({'pascal': 91, 'snake': 1247, 'upper': 32, 'dunder': 5, 'other': 5}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.cases.values()), 1380)
if __name__ == "__main__":
    unittest.main()
