"""hw_interface_check.py comparisons vs HARDWARE_INTERFACE.md anchors parity (#1962)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COMPARISONS = [(['Eq'], ['__name__', "'__main__'"]), (['NotIn'], ["'DEFECT'", "suction.get('law_status', '')"]), (['Lt'], ["text.count('[يُستكمل')", '5']), (['IsNot'], ['good', 'None']), (['In'], ["'--self-test'", 'args']), (['NotEq'], ['limits.get(key)', 'want']), (['NotEq'], ["limits.get('pid', {}).get(key)", 'want']), (['NotIn'], ["'tau != u'", 'freeze']), (['NotIn'], ["'err*u > 0'", 'freeze']), (['NotEq'], ["suction.get('force_cap_n')", '8.0']), (['NotEq'], ["suction.get('engage_serr_m')", '0.028']), (['NotEq'], ['len(cols)', '32']), (['NotEq'], ['cols[-10:]', "['rod_twist_max_deg', 'cube_lat_mm', 'engaged', 'suction_force_n'] + [f'spin{i}' for i in range(6)]"]), (['IsNot'], ['argv', 'None'])]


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
    if "hw_interface_check" not in doc:
        errs.append("HARDWARE_INTERFACE.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.d = (GD / "HARDWARE_INTERFACE.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\n_x = q < r\n", self.d))


if __name__ == "__main__":
    unittest.main()
