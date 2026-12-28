"""log_triage.py break/continue counts vs RUNBOOK.md (#2328). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.counts, Counter({}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 0)
if __name__ == "__main__":
    unittest.main()
