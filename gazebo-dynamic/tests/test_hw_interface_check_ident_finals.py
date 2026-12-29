"""hw_interface_check.py identifier finals vs HARDWARE_INTERFACE.md anchors parity (#3917)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 204
FINAL_HISTOGRAM = {'D': 4, 'S': 2, '_': 4, 'd': 16, 'e': 15, 'g': 3, 'h': 15, 'i': 5, 'k': 11, 'n': 11, 'r': 1, 's': 45, 't': 49, 'v': 11, 'x': 4, 'y': 8}


def identifier_finals(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value[-1])
    return out


def errors(script, doc):
    errs = []
    vals = identifier_finals(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != FINAL_HISTOGRAM:
        errs.append("identifier final histogram drifted; update pin")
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
