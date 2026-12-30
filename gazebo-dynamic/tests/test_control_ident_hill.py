"""control.py identifier hill vs CONTROL.md anchors parity (#5116)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_HILL = [183, 95.23588225876, 30.788121244315, 0.520414657152, 0.168241099696]
CHAR_HILL = [46, 20.866639987571, 16.380747194352, 0.453622608425, 0.356103199877]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def hill(vals):
    c = Counter(vals)
    n = len(vals)
    p = [x / n for x in c.values()]
    q0 = len(c)
    q1 = math.exp(-sum(q * math.log(q) for q in p))
    q2 = 1 / sum(q * q for q in p)
    return [q0, round(q1, 12), round(q2, 12), round(q1 / q0, 12), round(q2 / q0, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if hill(vals) != IDENT_HILL:
        errs.append("identifier hill profile drifted; update pin deliberately")
    if hill(list("".join(vals))) != CHAR_HILL:
        errs.append("identifier character hill profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzhill = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
