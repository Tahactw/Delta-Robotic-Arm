"""hw_interface_check.py parameter annotations vs HARDWARE_INTERFACE.md anchors parity (#1473)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PARAM_TYPES = [('check', [('contract', None)]), ('self_test', []), ('main', [('argv', None)]), ('walk', [('v', None), ('path', None)])]


def param_types(script):
    return [(n.name, [(a.arg, ast.unparse(a.annotation) if a.annotation else None)
                       for a in n.args.args])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FunctionDef)]


def errors(script, doc):
    errs = []
    if param_types(script) != PARAM_TYPES:
        errs.append(f"parameter annotations drifted: {param_types(script)}")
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
        self.assertTrue(errors(self.s + "\ndef extra(x: int):\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
