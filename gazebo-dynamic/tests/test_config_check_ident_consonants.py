"""config_check.py identifier consonants vs CONTROL.md anchors parity (#4008)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 556
CONSONANT_HISTOGRAM = {0: 5, 1: 16, 2: 112, 3: 179, 4: 113, 5: 57, 6: 36, 7: 31, 8: 4, 9: 2, 11: 1}


def identifier_consonants(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(sum(c.isalpha() and c not in "aeiouAEIOU"
                               for c in value))
    return out


def errors(script, doc):
    errs = []
    vals = identifier_consonants(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != CONSONANT_HISTOGRAM:
        errs.append("identifier consonant histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nbcdfg = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
