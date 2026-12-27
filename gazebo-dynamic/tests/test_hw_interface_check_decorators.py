"""hw_interface_check.py decorators vs HARDWARE_INTERFACE.md anchors parity (#1560)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DECORATORS = [('check', []), ('self_test', []), ('main', []), ('walk', [])]


def decorators(script):
    return [(n.name, [ast.unparse(d) for d in n.decorator_list])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, (ast.FunctionDef, ast.ClassDef))]


def errors(script, doc):
    errs = []
    if decorators(script) != DECORATORS:
        errs.append(f"decorators drifted: {decorators(script)}")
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
        self.assertTrue(errors(self.s + "\n@staticmethod\ndef extra():\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
