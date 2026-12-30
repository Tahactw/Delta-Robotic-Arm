"""control.py identifier fisher vs CONTROL.md anchors parity (#5446)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_FISHER = [66.95236993472, 0.934994693066, 62.600110577174]
CHAR_FISHER = [6.965921364061, 0.998644489675, 6.956478985732]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def fisher(vals):
    n = len(vals)
    v = len(set(vals))
    lo, hi = 1e-9, 1e6
    for _ in range(200):
        a = (lo + hi) / 2
        if a * math.log(1 + n / a) > v:
            hi = a
        else:
            lo = a
    a = (lo + hi) / 2
    x = n / (n + a)
    return [round(a, 12), round(x, 12), round(a * x, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if fisher(vals) != IDENT_FISHER:
        errs.append("identifier fisher profile drifted; update pin deliberately")
    if fisher(list("".join(vals))) != CHAR_FISHER:
        errs.append("identifier character fisher profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzfisher = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
