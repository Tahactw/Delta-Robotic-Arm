"""closure_report.py global/nonlocal names vs FILE_MAP.md (#2270). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def scope():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    names, kinds = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, (ast.Global, ast.Nonlocal)):
            kinds[type(n).__name__] += 1
            for nm in n.names:
                names[nm] += 1
    return names, kinds
class Scope(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.names, cls.kinds = scope()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_names_exact(self):
        self.assertEqual(self.names, Counter({}))
        self.assertEqual(self.kinds, Counter({}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.names.values()), 0)
if __name__ == "__main__":
    unittest.main()
