"""log_triage.py formatted-value conversions/roots vs RUNBOOK.md (#2839). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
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
        self.assertEqual(self.roots, Counter({'thresholds': 6, 'Constant': 6, 'len': 2, 'path': 9, 'row_number': 2, 'column': 2, 'raw': 3, 'seed': 4, 'r': 18, 'missed': 1, 'verdict': 1, 'map': 1, 'i': 1, 't': 1, 'pose': 4, 'tau': 1, 'cl': 1, 'self': 1, 'exc': 3, 'key': 2, 'ok': 1, 'name': 2, 'value': 1, 'missing': 1, 'fieldnames': 1, 'detail': 1}))
        self.assertEqual(self.conv, Counter({-1: 70, 114: 6}))
        self.assertEqual(self.specs, 20)
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.conv.values()), 76)
if __name__ == "__main__":
    unittest.main()
