"""config_check.py identifier initials vs CONTROL.md anchors parity (#3888)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 556
INITIAL_HISTOGRAM = {'A': 1, 'E': 3, 'I': 1, 'M': 1, 'O': 1, 'P': 19, 'R': 3, 'T': 4, 'V': 1, '_': 3, 'a': 48, 'b': 31, 'c': 26, 'd': 33, 'e': 26, 'f': 41, 'g': 16, 'h': 6, 'i': 18, 'j': 5, 'l': 12, 'm': 7, 'n': 2, 'o': 10, 'p': 36, 'r': 58, 's': 88, 't': 40, 'v': 6, 'w': 9, 'x': 1}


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
