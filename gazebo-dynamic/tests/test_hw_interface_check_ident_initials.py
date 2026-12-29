"""hw_interface_check.py identifier initials vs HARDWARE_INTERFACE.md anchors parity (#3887)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 204
INITIAL_HISTOGRAM = {'E': 2, 'P': 7, 'R': 2, '_': 4, 'a': 17, 'b': 2, 'c': 15, 'd': 2, 'e': 22, 'f': 5, 'g': 20, 'i': 11, 'j': 4, 'k': 10, 'l': 11, 'm': 7, 'n': 2, 'p': 18, 'r': 6, 's': 14, 't': 2, 'v': 7, 'w': 10, 'x': 4}


def identifier_initials(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value[0])
    return out


def errors(script, doc):
    errs = []
    vals = identifier_initials(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != INITIAL_HISTOGRAM:
        errs.append("identifier initial histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
