"""config_check.py return values vs CONTROL.md anchors parity (#2234)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
RETURNS = ['match', '(seed, belt)', "{'belt_mps': belt_mm / 1000.0, 'seeds': {int(seeds_match.group(1)), int(seeds_match.group(2))}, 'torque_nm': torque, 'suction_n': suction}", "{'seed': int(defaults.group(1)), 'belt_mps': float(defaults.group(2)), 'seeds': {int(seeds_match.group(1)), int(seeds_match.group(2))}}", "{'efforts': floats('effort'), 'suction_caps': floats('suction_cap'), 'track_bounds': track_bounds, 'seeds': seed_values}", 'abs(a - b) <= TOL', 'report', '1 if failed else 0', "sum((1 for c in self.checks if c['status'] == 'FAIL'))", "sum((1 for c in self.checks if c['status'] == 'WARN'))", "path.read_text(encoding='utf-8')", 'values', '2']


def returns(script):
    return [ast.unparse(n.value) if n.value else None
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Return)]


def errors(script, doc):
    errs = []
    if returns(script) != RETURNS:
        errs.append(f"returns drifted: {returns(script)}")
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
        self.assertTrue(errors(self.s + "\ndef _g():\n    return q\n", self.d))


if __name__ == "__main__":
    unittest.main()
