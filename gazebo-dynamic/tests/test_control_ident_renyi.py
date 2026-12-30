"""control.py identifier renyi vs CONTROL.md anchors parity (#5566)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_RENYI = [5.209486152841, 4.945160878941, 4.556356785266, 3.427128941702, 2.738953591646, 2.036778674997]
CHAR_RENYI = [3.828641396489, 3.303164364054, 3.038151710886, 2.796106693645, 2.667124081458, 2.328168110324]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def renyi(vals):
    n = len(vals)
    p = [f / n for f in Counter(vals).values()]

    def h(q):
        if q == 1:
            return -sum(x * math.log(x) for x in p)
        return math.log(sum(x ** q for x in p)) / (1 - q)

    return [round(h(q), 12) for q in (0, 0.5, 1, 2, 3, 10)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if renyi(vals) != IDENT_RENYI:
        errs.append("identifier renyi profile drifted; update pin deliberately")
    if renyi(list("".join(vals))) != CHAR_RENYI:
        errs.append("identifier character renyi profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrenyi = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
