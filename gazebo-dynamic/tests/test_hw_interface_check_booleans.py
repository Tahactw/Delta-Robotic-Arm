"""hw_interface_check.py boolean literals vs HARDWARE_INTERFACE.md anchors parity (#3074)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BOOLEANS = [False]


def booleans(script):
    return [n.value for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Constant) and isinstance(n.value, bool)]


def errors(script, doc):
    errs = []
    if booleans(script) != BOOLEANS:
        errs.append(f"booleans drifted: {booleans(script)}")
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
        self.assertTrue(errors(self.s + "\nq = True\n", self.d))


if __name__ == "__main__":
    unittest.main()
