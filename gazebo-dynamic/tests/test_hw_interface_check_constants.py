"""hw_interface_check.py module constants vs HARDWARE_INTERFACE.md anchors parity (#1503)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
CONSTANTS = ['EXPECTED', 'PID', 'REQUIRED_SIGNALS']


def constants(script):
    names = []
    for n in ast.parse(script).body:
        if isinstance(n, ast.Assign):
            names += [x.id for x in n.targets if isinstance(x, ast.Name)]
        if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name):
            names.append(n.target.id)
    return names


def errors(script, doc):
    errs = []
    if constants(script) != CONSTANTS:
        errs.append(f"module constants drifted: {constants(script)}")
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
        self.assertTrue(errors(self.s + "\nEXTRA = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
