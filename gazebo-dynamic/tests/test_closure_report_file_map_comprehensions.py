"""closure_report.py comprehension targets vs FILE_MAP.md (#1719). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def targets():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, (ast.ListComp, ast.SetComp, ast.DictComp,
                          ast.GeneratorExp)):
            for g in n.generators:
                out.append(ast.unparse(g.target))
    return Counter(out)
class CompTargets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets = targets()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_targets_exact(self):
        self.assertEqual(self.targets, Counter({'t':1,'v':1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.targets.values()), 2)
if __name__ == "__main__":
    unittest.main()
