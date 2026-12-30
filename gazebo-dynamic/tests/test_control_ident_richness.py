"""control.py identifier richness vs CONTROL.md anchors parity (#5026)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_RICH = [0.190031152648, 5.897092583179, 0.758289032207, 26.491788213385]
CHAR_RICH = [0.008963367108, 0.642117502474, 0.448148078454, 5.267315854894]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def richness(vals):
    n = len(vals)
    v = len(set(vals))
    return [
        round(v / n, 12),
        round(v / math.sqrt(n), 12),
        round(math.log(v) / math.log(n), 12),
        round((v - 1) / math.log(n), 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if richness(vals) != IDENT_RICH:
        errs.append("identifier richness profile drifted; update pin deliberately")
    if richness(list("".join(vals))) != CHAR_RICH:
        errs.append("identifier character richness profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrich = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
