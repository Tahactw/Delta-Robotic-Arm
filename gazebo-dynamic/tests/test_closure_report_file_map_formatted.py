"""closure_report.py formatted-value conversions/roots vs FILE_MAP.md (#2841). Static AST/text only."""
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
    return type(e).__name__
def formatted():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    conv, roots, specs = Counter(), Counter(), 0
    for n in ast.walk(tree):
        if isinstance(n, ast.FormattedValue):
            conv[n.conversion] += 1
            roots[root(n.value)] += 1
            if n.format_spec is not None:
                specs += 1
    return roots, conv, specs
class Formatted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.conv, cls.specs = formatted()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({'Constant': 6, 'match': 1, 'COLUMN': 3, 'thresholds': 1, 'fail_mm': 3, 'format': 1, 'path': 4, 'seed_label': 1, 'stats': 4, 'worst': 2, 'count': 2, 'reader': 1, 'seen': 1, 'exc': 1}))
        self.assertEqual(self.conv, Counter({-1: 31}))
        self.assertEqual(self.specs, 19)
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.conv.values()), 31)
if __name__ == "__main__":
    unittest.main()
