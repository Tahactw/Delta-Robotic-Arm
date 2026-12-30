"""control.py identifier evenness vs CONTROL.md anchors parity (#5056)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_EVEN = [0.874626911674, 0.168241099696, 0.520414657152]
CHAR_EVEN = [0.793532586696, 0.356103199877, 0.453622608425]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def evenness(vals):
    c = Counter(vals)
    n = len(vals)
    v = len(c)
    p = [x / n for x in c.values()]
    h = -sum(q * math.log2(q) for q in p)
    d = sum(q * q for q in p)
    return [
        round(h / math.log2(v), 12),
        round((1 / d) / v, 12),
        round(math.exp(h * math.log(2)) / v, 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if evenness(vals) != IDENT_EVEN:
        errs.append("identifier evenness profile drifted; update pin deliberately")
    if evenness(list("".join(vals))) != CHAR_EVEN:
        errs.append("identifier character evenness profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzeven = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
