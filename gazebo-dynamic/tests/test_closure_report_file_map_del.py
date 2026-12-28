"""closure_report.py del statement count/targets vs FILE_MAP.md (#2391). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
def root(e):
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def deletes():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    targets, count = Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.Delete):
            count += 1
            for t in n.targets:
                targets[root(t)] += 1
    return targets, count
class Deletes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets, cls.count = deletes()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_targets_exact(self):
        self.assertEqual(self.targets, Counter({}))
        self.assertEqual(self.count, 0)
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.targets.values()), 0)
if __name__ == "__main__":
    unittest.main()
