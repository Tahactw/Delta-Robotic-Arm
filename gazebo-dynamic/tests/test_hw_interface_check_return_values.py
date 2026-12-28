"""hw_interface_check.py return values vs HARDWARE_INTERFACE.md anchors parity (#2233)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
RETURNS = ['errors', '0', '0 if not errors else 1', 'self_test()', '2']


def returns(script):
    return [ast.unparse(n.value) if n.value else None
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Return)]


def errors(script, doc):
    errs = []
    if returns(script) != RETURNS:
        errs.append(f"returns drifted: {returns(script)}")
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
        self.assertTrue(errors(self.s + "\ndef _g():\n    return q\n", self.d))


if __name__ == "__main__":
    unittest.main()
