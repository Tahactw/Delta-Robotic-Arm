"""hw_interface_check.py bool ops vs HARDWARE_INTERFACE.md anchors parity (#1931)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BOOLOPS = [('Or', ["'tau != u' not in freeze", "'err*u > 0' not in freeze"]), ('Or', ["suction.get('force_cap_n') != 8.0", "suction.get('engage_serr_m') != 0.028"]), ('Or', ['len(cols) != 32', "cols[-10:] != ['rod_twist_max_deg', 'cube_lat_mm', 'engaged', 'suction_force_n'] + [f'spin{i}' for i in range(6)]"]), ('And', ['isinstance', 'not math.isfinite(v)'])]


def boolops(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.BoolOp):
            roots = []
            for v in n.values:
                x = v
                while isinstance(x, (ast.Attribute, ast.Subscript, ast.Call)):
                    x = x.value if not isinstance(x, ast.Call) else x.func
                roots.append(x.id if isinstance(x, ast.Name) else ast.unparse(v))
            out.append((type(n.op).__name__, roots))
    return out


def errors(script, doc):
    errs = []
    if boolops(script) != BOOLOPS:
        errs.append(f"bool ops drifted: {boolops(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q or r\n", self.d))


if __name__ == "__main__":
    unittest.main()
