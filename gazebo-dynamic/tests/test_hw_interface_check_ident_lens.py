"""hw_interface_check.py identifier lengths vs HARDWARE_INTERFACE.md anchors parity (#3797)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 204
TOP_IDENTS = [('id', 'REQUIRED_SIGNALS', 16), ('id', 'REQUIRED_SIGNALS', 16), ('arg', 'ensure_ascii', 12), ('id', 'isinstance', 10), ('id', 'isinstance', 10)]
LENGTH_HISTOGRAM = {1: 21, 3: 33, 4: 52, 5: 20, 6: 44, 7: 10, 8: 13, 9: 5, 10: 3, 12: 1, 16: 2}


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
        self.assertTrue(errors(self.s + "\nlonger_identifier_name = 1\n",
                               self.d))


if __name__ == "__main__":
    unittest.main()
