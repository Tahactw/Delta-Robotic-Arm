"""config_check.py identifier lowercase vs CONTROL.md anchors parity (#4068)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 556
LOWERCASE_HISTOGRAM = {0: 7, 1: 14, 2: 4, 3: 110, 4: 114, 5: 71, 6: 93, 7: 23, 8: 46, 9: 24, 10: 14, 11: 31, 12: 3, 14: 1, 17: 1}


def identifier_lowercase(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(sum(c.islower() for c in value))
    return out


def errors(script, doc):
    errs = []
    vals = identifier_lowercase(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != LOWERCASE_HISTOGRAM:
        errs.append("identifier lowercase histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nabcdef = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
