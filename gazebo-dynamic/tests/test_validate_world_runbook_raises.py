"""validate_world.py raise types vs RUNBOOK.md (#1816). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def raises():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Raise):
            if n.exc is None:
                out.append("<bare>")
            elif isinstance(n.exc, ast.Call):
                out.append(ast.unparse(n.exc.func))
            else:
                out.append(ast.unparse(n.exc))
    return Counter(out)
class Raises(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raises = raises()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_raises_exact(self):
        self.assertEqual(self.raises, Counter({'SystemExit': 1}))
    def test_absent_from_doc(self):
        for name in ('SystemExit', 'validate_world'):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.raises.values()), 1)
if __name__ == "__main__":
    unittest.main()
