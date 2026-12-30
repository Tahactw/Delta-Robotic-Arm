"""control.py identifier rarefaction vs CONTROL.md anchors parity (#5086)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_RARE = [61.362682958, 111.061528519, 152.368997965, 172.436374382]
CHAR_RARE = [33.33781365, 38.994676113, 43.241892036, 45.080270309]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def rarefaction(vals):
    c = list(Counter(vals).values())
    n = len(vals)
    out = []
    for frac in (0.1, 0.25, 0.5, 0.75):
        m = int(n * frac)
        out.append(round(sum(1 - math.comb(n - x, m) / math.comb(n, m) for x in c), 9))
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if rarefaction(vals) != IDENT_RARE:
        errs.append("identifier rarefaction profile drifted; update pin deliberately")
    if rarefaction(list("".join(vals))) != CHAR_RARE:
        errs.append("identifier character rarefaction profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrare = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
