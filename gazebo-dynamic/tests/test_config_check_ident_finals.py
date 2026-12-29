"""config_check.py identifier finals vs CONTROL.md anchors parity (#3918)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 556
FINAL_HISTOGRAM = {'I': 1, 'L': 4, 'T': 2, '_': 3, 'a': 2, 'b': 2, 'c': 24, 'd': 35, 'e': 48, 'f': 11, 'g': 7, 'h': 34, 'i': 1, 'k': 16, 'l': 6, 'm': 9, 'n': 25, 'p': 15, 'r': 44, 's': 92, 't': 167, 'v': 2, 'w': 3, 'y': 3}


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
        self.assertTrue(errors(self.s + "\nzzq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
