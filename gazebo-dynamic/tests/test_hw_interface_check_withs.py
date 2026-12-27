"""hw_interface_check.py with-statement contexts vs HARDWARE_INTERFACE.md anchors parity (#1635)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
WITHS = []


def withs(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.With):
            out += [ast.unparse(i.context_expr) for i in n.items]
    return out


def errors(script, doc):
    errs = []
    if withs(script) != WITHS:
        errs.append(f"with contexts drifted: {withs(script)}")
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
        self.assertTrue(errors(self.s + "\nwith open('x') as f:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
