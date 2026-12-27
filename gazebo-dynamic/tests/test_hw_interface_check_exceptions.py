"""hw_interface_check.py raised exceptions vs HARDWARE_INTERFACE.md anchors parity (#1380)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
RAISES = []


def raises(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.Raise):
            e = n.exc
            out.append(e.func.id if isinstance(e, ast.Call)
                       and isinstance(e.func, ast.Name)
                       else type(e).__name__ if e else "bare")
    return out


def errors(script, doc):
    errs = []
    if raises(script) != RAISES:
        errs.append(f"raised exceptions drifted: {raises(script)}")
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
        self.assertTrue(errors(self.s + "\nraise RuntimeError('x')\n", self.d))


if __name__ == "__main__":
    unittest.main()
