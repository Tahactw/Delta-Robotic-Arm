"""hw_interface_check.py identifier cases vs HARDWARE_INTERFACE.md anchors parity (#3827)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 204
CASE_HISTOGRAM = {'lower': 188, 'lower_snake': 5, 'pascal': 5, 'upper': 4, 'upper_snake': 2}


def case_of(value):
    s = value.strip("_")
    if not s:
        return "underscore"
    if s.isupper():
        return "upper_snake" if "_" in s else "upper"
    if s.islower():
        return "lower_snake" if "_" in s else "lower"
    if s[0].isupper():
        return "pascal"
    return "mixed"


def identifier_cases(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append((field, value, case_of(value)))
    return out


def errors(script, doc):
    errs = []
    vals = identifier_cases(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(x[2] for x in vals).items())) != CASE_HISTOGRAM:
        errs.append("identifier case histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nCamelCaseName = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
