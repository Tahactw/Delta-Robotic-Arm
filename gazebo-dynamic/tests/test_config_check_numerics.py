"""config_check.py numeric literals vs CONTROL.md anchors parity (#2985)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NUMERICS = [1e-09, 0, 1, 0, 1, 1, 1, 1, 1, 1000.0, 2, 0, 1, 1, 1, 2, 0, 0, 1, 2, 1, 2, 0, 1, 2]


def numerics(script):
    return [n.value for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Constant)
            and isinstance(n.value, (int, float))
            and not isinstance(n.value, bool)]


def errors(script, doc):
    errs = []
    if numerics(script) != NUMERICS:
        errs.append(f"numerics drifted: {numerics(script)}")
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
        self.assertTrue(errors(self.s + "\nq = 7\n", self.d))


if __name__ == "__main__":
    unittest.main()
