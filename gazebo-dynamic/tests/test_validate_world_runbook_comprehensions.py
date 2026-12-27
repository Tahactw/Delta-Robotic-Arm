"""validate_world.py comprehension targets vs RUNBOOK.md (#1718). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.targets, Counter({'e':9,'p':4,'v':4,'r':3,'report':3,'path':1,'model':1,'link':1,'root':1,'child':1,'ref':1,'(k, v)':1,'n':1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.targets.values()), 31)
if __name__ == "__main__":
    unittest.main()
