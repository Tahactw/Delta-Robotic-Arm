"""hw_interface_check.py for loops vs HARDWARE_INTERFACE.md anchors parity (#2474)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FOR_TARGETS = ['(key, want)', '(key, want)', 'e', '(k, x)', '(i, x)']


def for_targets(script):
    return [ast.unparse(n.target)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, (ast.For, ast.AsyncFor))]


def errors(script, doc):
    errs = []
    if for_targets(script) != FOR_TARGETS:
        errs.append(f"for targets drifted: {for_targets(script)}")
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
        self.assertTrue(errors(self.s + "\nfor q in []:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
