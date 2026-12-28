"""hw_interface_check.py loop control vs HARDWARE_INTERFACE.md anchors parity (#2323)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LOOP_CONTROL = (0, 0)


def loop_control(script):
    nodes = list(ast.walk(ast.parse(script)))
    return (sum(isinstance(n, ast.Break) for n in nodes),
            sum(isinstance(n, ast.Continue) for n in nodes))


def errors(script, doc):
    errs = []
    if loop_control(script) != LOOP_CONTROL:
        errs.append(f"loop control drifted: {loop_control(script)}")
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
        self.assertTrue(errors(self.s + "\nfor _i in []:\n    break\n", self.d))


if __name__ == "__main__":
    unittest.main()
