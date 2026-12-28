"""hw_interface_check.py numeric literals vs HARDWARE_INTERFACE.md anchors parity (#2984)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NUMERICS = [1.4, 8.0, 0.55, 1.2, 0.03, 0, 5, 2, 0, 1, 8.0, 0.028, 32, 1, 0, 10, 6]


def numerics(script):
    return [n.value for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Constant)
            and isinstance(n.value, (int, float))
            and not isinstance(n.value, bool)]


def errors(script, doc):
    errs = []
    if numerics(script) != NUMERICS:
        errs.append(f"numerics drifted: {numerics(script)}")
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
        self.assertTrue(errors(self.s + "\nq = 7\n", self.d))


if __name__ == "__main__":
    unittest.main()
