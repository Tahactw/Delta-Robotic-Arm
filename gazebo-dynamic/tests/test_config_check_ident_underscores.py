"""config_check.py identifier underscores vs CONTROL.md anchors parity (#3858)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 556
UNDERSCORE_HISTOGRAM = {0: 473, 1: 78, 2: 2, 4: 3}


def identifier_underscores(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append((field, value, value.count("_")))
    return out


def errors(script, doc):
    errs = []
    vals = identifier_underscores(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(x[2] for x in vals).items())) != UNDERSCORE_HISTOGRAM:
        errs.append("identifier underscore histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\na_b_c = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
