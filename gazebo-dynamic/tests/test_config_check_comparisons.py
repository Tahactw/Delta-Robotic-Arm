"""config_check.py comparisons vs CONTROL.md anchors parity (#1963)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COMPARISONS = [(['Eq'], ['__name__', "'__main__'"]), (['Is'], ['match', 'None']), (['LtE'], ['abs(a - b)', 'TOL']), (['Is'], ['bounds', 'None']), (['In'], ["'TrackController'", "plugin.get('name') or ''"]), (['LtE', 'LtE'], ['bounds[0] - TOL', 'belt_default', 'bounds[1] + TOL']), (['Eq'], ['doc_seeds', 'book_seeds']), (['In'], ['seed_default', 'doc_seeds']), (['Eq'], ["book['seed']", 'seed_default']), (['Gt'], ['report.failures', '0']), (['Is'], ['elem.text', 'None']), (['Gt'], ['report.warnings', '0']), (['IsNot'], ['low', 'None']), (['IsNot'], ['high', 'None']), (['Eq'], ['int(s)', 'seed_default']), (['Eq'], ["c['status']", "'FAIL'"]), (['Eq'], ["c['status']", "'WARN'"])]


def comparisons(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.Compare):
            out.append(([type(o).__name__ for o in n.ops],
                        [ast.unparse(n.left)] +
                        [ast.unparse(c) for c in n.comparators]))
    return out


def errors(script, doc):
    errs = []
    if comparisons(script) != COMPARISONS:
        errs.append(f"comparisons drifted: {comparisons(script)}")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\n_x = q < r\n", self.d))


if __name__ == "__main__":
    unittest.main()
