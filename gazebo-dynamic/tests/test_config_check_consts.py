"""config_check.py constant literals vs CONTROL.md anchors parity (#2805)."""
import ast
import collections
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
CONST_TYPES = {'str': 190, 'float': 2, 'NoneType': 15, 'int': 23, 'bool': 1}


def const_types(script):
    return dict(collections.Counter(
        type(n.value).__name__
        for n in ast.walk(ast.parse(script))
        if isinstance(n, ast.Constant)))


def errors(script, doc):
    errs = []
    if const_types(script) != CONST_TYPES:
        errs.append(f"const types drifted: {const_types(script)}")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
