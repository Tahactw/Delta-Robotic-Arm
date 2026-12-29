"""config_check.py identifier lengths vs CONTROL.md anchors parity (#3798)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 556
TOP_IDENTS = [('name', 'xml.etree.ElementTree', 21), ('arg', 'default_factory', 15), ('attr', 'ArgumentParser', 14), ('id', 'parse_runbook', 13), ('name', 'parse_runbook', 13)]
LENGTH_HISTOGRAM = {1: 15, 2: 6, 3: 103, 4: 120, 5: 66, 6: 97, 7: 27, 8: 21, 9: 26, 10: 27, 11: 12, 12: 31, 13: 2, 14: 1, 15: 1, 21: 1}


def identifier_lengths(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append((field, value, len(value)))
    return out


def errors(script, doc):
    errs = []
    vals = identifier_lengths(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if sorted(vals, key=lambda x: (-x[2], x[1], x[0]))[:5] != TOP_IDENTS:
        errs.append("top identifier lengths drifted; update pin deliberately")
    if dict(sorted(Counter(x[2] for x in vals).items())) != LENGTH_HISTOGRAM:
        errs.append("identifier length histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nlonger_identifier_name = 1\n",
                               self.d))


if __name__ == "__main__":
    unittest.main()
