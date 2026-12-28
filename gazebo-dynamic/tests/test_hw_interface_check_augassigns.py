"""hw_interface_check.py augmented assignments vs HARDWARE_INTERFACE.md anchors parity (#2293)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
AUGASSIGNS = []


def augassigns(script):
    return [(type(n.op).__name__, ast.unparse(n.target))
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.AugAssign)]


def errors(script, doc):
    errs = []
    if augassigns(script) != AUGASSIGNS:
        errs.append(f"augassigns drifted: {augassigns(script)}")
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
        self.assertTrue(errors(self.s + "\nq = 0\nq += 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
