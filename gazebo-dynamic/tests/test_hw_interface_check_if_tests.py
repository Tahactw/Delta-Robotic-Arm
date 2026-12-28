"""hw_interface_check.py if statements vs HARDWARE_INTERFACE.md anchors parity (#2504)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IF_TESTS = ["__name__ == '__main__'", 'missing', "'tau != u' not in freeze or 'err*u > 0' not in freeze", "suction.get('force_cap_n') != 8.0 or suction.get('engage_serr_m') != 0.028", "'DEFECT' not in suction.get('law_status', '')", "len(cols) != 32 or cols[-10:] != ['rod_twist_max_deg', 'cube_lat_mm', 'engaged', 'suction_force_n'] + [f'spin{i}' for i in range(6)]", "text.count('[يُستكمل') < 5", 'good is not None', "'--self-test' in args", 'not path.exists()', 'limits.get(key) != want', "limits.get('pid', {}).get(key) != want", 'isinstance(v, float) and (not math.isfinite(v))', 'isinstance(v, dict)', 'isinstance(v, list)']


def if_tests(script):
    return [ast.unparse(n.test)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.If)]


def errors(script, doc):
    errs = []
    if if_tests(script) != IF_TESTS:
        errs.append(f"if tests drifted: {if_tests(script)}")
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
        self.assertTrue(errors(self.s + "\nif q:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
