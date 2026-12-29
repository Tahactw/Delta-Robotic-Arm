"""hw_interface_check.py identifier vowels vs HARDWARE_INTERFACE.md anchors parity (#3947)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 204
VOWEL_HISTOGRAM = {0: 19, 1: 90, 2: 73, 3: 14, 4: 4, 5: 1, 6: 3}


def identifier_vowels(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(sum(c in "aeiouAEIOU" for c in value))
    return out


def errors(script, doc):
    errs = []
    vals = identifier_vowels(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != VOWEL_HISTOGRAM:
        errs.append("identifier vowel histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\naeiou = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
