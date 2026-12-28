"""log_triage.py tuple literal sizes/element roots vs RUNBOOK.md (#2689). Static AST/text only."""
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
    return ast.unparse(e)
def tuples():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    sizes, roots = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Tuple):
            sizes[len(n.elts)] += 1
            for e in n.elts:
                roots[root(e)] += 1
    return roots, sizes
class Tuples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.sizes = tuples()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({"'tau0'": 2, "'tau1'": 2, "'tau2'": 2, "'q0'": 1, "'q1'": 1, "'q2'": 1, "'px'": 1, "'py'": 1, "'pz'": 1, "'t'": 1, "'closure_mm'": 1, "'cubes'": 1, "'sorted'": 1, "'verified'": 1, 'cubes': 1, 'sorted_count': 1, 'verified': 1, 'result': 3, 'index': 1, 'row': 1, 'i': 1, 't': 2, 'name': 3, 'ok': 2, 'detail': 2, 'value': 1, 'self': 10, 'TypeError': 1, 'ValueError': 1, 'OSError': 2, 'UnicodeDecodeError': 2, 'json': 1, 'csv': 1, '0.2': 8, 'cl': 1, 'tau': 1, "'--torque-cap'": 1, "'--closure-warn-mm'": 1, "'--closure-fail-mm'": 1, "'--max-saturation-pct'": 1, "'--stale-gap-factor'": 1, 'a': 1, 'b': 1, '0.1': 4, 'str': 2, 'bool': 1, '2.0': 1, '3.5': 1, '3.6': 1, '4.0': 1, 'float': 1, '1.4': 3, '0.5': 1}))
        self.assertEqual(self.sizes, Counter({3: 10, 9: 1, 2: 12, 5: 2, 1: 14}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.sizes.values()), 39)
if __name__ == "__main__":
    unittest.main()
