"""validate_world.py import statement kinds/module roots vs RUNBOOK.md (#2450). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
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
        self.assertEqual(self.roots, Counter({'__future__': 1, 'argparse': 1, 'glob': 1, 'json': 1, 'math': 1, 'os': 1, 're': 1, 'sys': 1, 'xml': 1, 'collections': 1, 'dataclasses': 1, 'pathlib': 1, 'typing': 1, 'urllib': 1}))
        self.assertEqual(self.kinds, Counter({'ImportFrom': 6, 'Import': 8}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 14)
if __name__ == "__main__":
    unittest.main()
