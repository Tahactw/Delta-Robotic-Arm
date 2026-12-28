"""closure_report.py break/continue counts vs FILE_MAP.md (#2330). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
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
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 0)
if __name__ == "__main__":
    unittest.main()
