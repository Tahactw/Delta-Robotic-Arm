"""control.py identifier katz-backoff vs CONTROL.md anchors parity (#6316)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_KATZ = [4.556356785266, 4.874248050765, 0.003922713945]
CHAR_KATZ = [3.038151710886, 3.488025488855, 0.017105092232]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def katz_backoff(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    discount = 0.75
    cutoff = 5
    seen = [f for f in freq if f > cutoff]
    mass = sum(discount * f / n for f in seen)
    alpha = (1 - mass) / max(v - len(seen), 1)
    p = [discount * f / n if f > cutoff else alpha for f in freq]
    ent = sum(-x * math.log(x) for x in p)
    return [round(plugin, 12), round(ent, 12), round(alpha, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if katz_backoff(vals) != IDENT_KATZ:
        errs.append("identifier katz-backoff profile drifted; update pin deliberately")
    if katz_backoff(list("".join(vals))) != CHAR_KATZ:
        errs.append("identifier character katz-backoff profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzkatz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
