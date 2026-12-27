"""hw_interface_check.py default arguments vs HARDWARE_INTERFACE.md anchors parity (#1780)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DEFAULTS = [('argv', 'None'), ('path', "''")]


def defaults(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.FunctionDef):
            args, defs = n.args.args, n.args.defaults
            out += [(a.arg, ast.unparse(d))
                    for a, d in zip(args[len(args) - len(defs):], defs)]
            out += [(a.arg, ast.unparse(d))
                    for a, d in zip(n.args.kwonlyargs, n.args.kw_defaults) if d]
    return out


def errors(script, doc):
    errs = []
    if defaults(script) != DEFAULTS:
        errs.append(f"defaults drifted: {defaults(script)}")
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
        self.assertTrue(errors(self.s + "\ndef extra(q=1):\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
