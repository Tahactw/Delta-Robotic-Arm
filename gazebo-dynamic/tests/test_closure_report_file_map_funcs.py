"""closure_report.py function definition kinds/names vs FILE_MAP.md (#2601). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def funcs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    names, kinds = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            kinds[type(n).__name__] += 1
            names[n.name] += 1
    return names, kinds
class Funcs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.names, cls.kinds = funcs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_names_exact(self):
        self.assertEqual(self.names, Counter({'percentile': 1, 'summarize': 1, 'seed_label': 1, 'read_closure': 1, 'file_digest': 1, 'report': 1, 'self_test': 1, 'default_paths': 1, 'main': 1}))
        self.assertEqual(self.kinds, Counter({'FunctionDef': 9}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.names.values()), 9)
if __name__ == "__main__":
    unittest.main()
