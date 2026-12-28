"""hw_interface_check.py subscripts vs HARDWARE_INTERFACE.md anchors parity (#1900)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SUBSCRIPTS = [('sys', '1:'), ('cols', '-10:'), ('args', '0')]


def subscripts(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.Subscript):
            x = n.value
            while isinstance(x, (ast.Attribute, ast.Subscript)):
                x = x.value
            out.append((x.id if isinstance(x, ast.Name) else ast.unparse(x),
                        ast.unparse(n.slice)))
    return out


def errors(script, doc):
    errs = []
    if subscripts(script) != SUBSCRIPTS:
        errs.append(f"subscripts drifted: {subscripts(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q[0]\n", self.d))


if __name__ == "__main__":
    unittest.main()
