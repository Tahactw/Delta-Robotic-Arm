"""hw_interface_check.py exception handlers vs HARDWARE_INTERFACE.md anchors parity (#1593)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
HANDLERS = []


def handlers(script):
    return [ast.unparse(n.type) if n.type else None
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.ExceptHandler)]


def errors(script, doc):
    errs = []
    if handlers(script) != HANDLERS:
        errs.append(f"exception handlers drifted: {handlers(script)}")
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
        self.assertTrue(errors(self.s + "\ntry:\n    pass\nexcept RuntimeError:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
