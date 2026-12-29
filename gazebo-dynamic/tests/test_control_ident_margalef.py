"""control.py identifier margalef vs CONTROL.md anchors parity (#5476)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_MARG = [26.491788213385, 26.637347489283, 60.999596626896]
CHAR_MARG = [5.267315854894, 5.384367318336, 12.12844296757]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def margalef(vals):
    n = len(vals)
    v = len(set(vals))
    return [round((v - 1) / math.log(n), 12), round(v / math.log(n), 12), round((v - 1) / math.log10(n), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if margalef(vals) != IDENT_MARG:
        errs.append("identifier margalef profile drifted; update pin deliberately")
    if margalef(list("".join(vals))) != CHAR_MARG:
        errs.append("identifier character margalef profile drifted; update pin")
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzmarg = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
