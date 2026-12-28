"""hw_interface_check.py attribute accesses vs HARDWARE_INTERFACE.md anchors parity (#2624)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
ATTRS = ['get', 'items', 'items', 'get', 'get', 'get', 'dumps', 'exit', 'get', 'append', 'append', 'append', 'get', 'append', 'append', 'count', 'append', 'exists', 'loads', 'argv', 'parent', 'exists', 'loads', 'get', 'get', 'append', 'get', 'append', 'get', 'get', 'get', 'append', 'read_text', 'parent', 'stderr', 'read_text', 'isfinite', 'items', 'parent', 'get', 'parent', 'parent', 'resolve', 'get', 'get', 'parent', 'resolve', 'get', 'resolve']


def attrs(script):
    return [n.attr
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Attribute)]


def errors(script, doc):
    errs = []
    if attrs(script) != ATTRS:
        errs.append(f"attrs drifted: {attrs(script)}")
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
        self.assertTrue(errors(self.s + "\nq.x\n", self.d))


if __name__ == "__main__":
    unittest.main()
