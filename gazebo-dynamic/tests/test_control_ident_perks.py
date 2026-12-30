"""control.py identifier perks vs CONTROL.md anchors parity (#6196)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_PERKS = [4.556356785266, 4.469195021822, -0.087161763444]
CHAR_PERKS = [3.038151710886, 3.034303512516, -0.00384819837]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def psi(x):
    r = 0
    while x < 10:
        r -= 1 / x
        x += 1
    return r + math.log(x) - 1 / (2 * x) - 1 / (12 * x * x) + 1 / (120 * x ** 4)


def perks(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    total = n + 1
    est = psi(total + 1) - sum(((f + 1 / v) / total) * psi(f + 1 / v + 1) for f in freq)
    return [round(plugin, 12), round(est, 12), round(est - plugin, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if perks(vals) != IDENT_PERKS:
        errs.append("identifier perks profile drifted; update pin deliberately")
    if perks(list("".join(vals))) != CHAR_PERKS:
        errs.append("identifier character perks profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzperks = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
