"""gen_world.py identifier hill vs README.md anchors parity (#5118)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_HILL = [168, 103.476756575457, 67.05298013245, 0.615933074854, 0.399124881741]
CHAR_HILL = [48, 26.518803961913, 21.235792720303, 0.55247508254, 0.44241234834]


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
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzhill = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
