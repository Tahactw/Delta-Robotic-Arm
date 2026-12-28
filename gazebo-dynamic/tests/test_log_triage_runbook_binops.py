"""log_triage.py binop operand roots vs RUNBOOK.md (#1997). Static AST/text only."""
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
def binops():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    roots, ops = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.BinOp):
            ops[type(n.op).__name__] += 1
            roots[root(n.left)] += 1
            roots[root(n.right)] += 1
    return roots, ops
class BinOps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots, cls.ops = binops()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_roots_exact(self):
        self.assertEqual(self.roots, Counter({"('t', 'closure_mm')": 1, 'TORQUE_COLUMNS': 1, 'triage': 2, 'len': 5, '(0.2,)': 5, '20': 2, 'self': 4, 'cubes': 3, 'verified': 1, 'sorted_count': 1, 'index': 1, '2': 1, '100.0': 1, 'b': 1, 'a': 1, 'thresholds': 2, 'positive': 1, 'results_dir': 2, 'seed': 4, '(0.1,)': 4, 'lines': 1, "'\\n'": 1, 'Path': 1, "'results'": 1, "'ANOMALY: '": 1, 'r': 3, 'directory': 2, 'i': 8, '0.001': 1, 'name': 1, 'ok': 1, '0.011': 3, '(2.0,)': 1, '(0.2, 3.5, 3.6, 0.2, 4.0)': 1, '(0.2,) * 15': 1, '(1.4,) * 6': 1, '(0.1,) * 94': 1, '100': 2, '(1.4,) + (0.1,) * 24 + (1.4,)': 1, '(0.1,) * 74': 1, 'tuple': 3, 'float': 1, '(0.2,) * 18': 1, '1': 3, '15': 1, '(1.4,)': 3, '6': 1, '94': 1, '(1.4,) + (0.1,) * 24': 1, '74': 1, '(0.5,)': 1, '18': 1, '1e-09': 1, '(0.1,) * 24': 1, '24': 1, '0.5': 1}))
        self.assertEqual(self.ops, Counter({'Add': 20, 'Div': 6, 'Mult': 17, 'Sub': 6}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.roots.values()), 98)
if __name__ == "__main__":
    unittest.main()
