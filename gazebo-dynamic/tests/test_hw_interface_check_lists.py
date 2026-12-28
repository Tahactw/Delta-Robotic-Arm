"""hw_interface_check.py list literals vs HARDWARE_INTERFACE.md anchors parity (#2714)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LIST_SIZES = [0, 0, 0, 0, 4]


def list_sizes(script):
    return [len(n.elts)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.List)]


def errors(script, doc):
    errs = []
    if list_sizes(script) != LIST_SIZES:
        errs.append(f"list sizes drifted: {list_sizes(script)}")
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
        self.assertTrue(errors(self.s + "\nq = [1]\n", self.d))


if __name__ == "__main__":
    unittest.main()
