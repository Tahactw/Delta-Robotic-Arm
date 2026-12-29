"""hw_interface_check.py identifier lowercase vs HARDWARE_INTERFACE.md anchors parity (#4067)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 204
LOWERCASE_HISTOGRAM = {0: 6, 1: 21, 3: 36, 4: 51, 5: 20, 6: 44, 7: 10, 8: 11, 9: 1, 10: 3, 11: 1}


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
        self.assertTrue(errors(self.s + "\nabcdef = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
