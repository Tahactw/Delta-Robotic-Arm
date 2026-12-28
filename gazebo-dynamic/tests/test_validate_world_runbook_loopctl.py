"""validate_world.py break/continue counts vs RUNBOOK.md (#2329). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def loopctl():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(type(n).__name__ for n in ast.walk(tree)
                   if isinstance(n, (ast.Break, ast.Continue)))
class LoopCtl(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.counts = loopctl()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'Break': 1, 'Continue': 10}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 11)
if __name__ == "__main__":
    unittest.main()
