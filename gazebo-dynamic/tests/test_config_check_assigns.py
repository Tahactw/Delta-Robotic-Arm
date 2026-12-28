"""config_check.py plain assignments vs CONTROL.md anchors parity (#2955)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
ASSIGN_TARGETS = [['TOL'], ['match'], ['seed'], ['belt'], ['belt_mm'], ['seeds_match'], ['torque'], ['suction'], ['defaults'], ['seeds_match'], ['seed_values'], ['report'], ['run_sh'], ['readme'], ['runbook'], ['world'], ['(seed_default, belt_default)'], ['doc'], ['book'], ['sdf'], ['bounds'], ['torque'], ['suction'], ['parser'], ['args'], ['overrides'], ['failed'], ['root'], ['report'], ['low'], ['high'], ['value'], ['track_bounds']]


def assign_targets(script):
    return [[ast.unparse(x) for x in n.targets]
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Assign)]


def errors(script, doc):
    errs = []
    if assign_targets(script) != ASSIGN_TARGETS:
        errs.append(f"assign targets drifted: {assign_targets(script)}")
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
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
